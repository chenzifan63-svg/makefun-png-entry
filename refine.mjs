import {parseDeflate,parseTokens,tokenBits} from './phrase-graph.mjs';
import {emitBlock} from './deflate.mjs';
import {rebuildWindow} from './local-parse.mjs';

// Search actual block transmission cost at coarse cuts, then refine the best cut.
function splitPlan(tokens){
  const n=tokens.length,whole=tokenBits(tokens,0,n);let bits=whole,cut=0;
  if(n>=240){
    const price=i=>{
      if(i<64||i>n-64)return;
      const size=tokenBits(tokens,0,i)+tokenBits(tokens,i,n);
      if(size<bits){bits=size;cut=i;}
    };
    const step=Math.max(64,Math.floor(n/14));
    for(let i=step;i<n-64;i+=step)price(i);
    if(cut)for(const div of [4,16]){
      const center=cut,delta=Math.max(1,Math.floor(step/div));
      for(let j=-3;j<=3;j++)price(center+j*delta);
    }
  }
  return {tokens,bits,cut};
}
function windows(tape,block,tokens){
  const list=[];
  for(let first=block.begin;first<block.stop;){
    let last=first+1;
    while(last<block.stop && tape.start[last+1]-tape.start[first]<=24576 && last-first<1800)last++;
    const n=tape.start[last]-tape.start[first];
    if(last-first>=64 && n>=256){
      const bits=tokenBits(tokens,first,last);
      // Concentrate dense work on expensive windows with many overlapping
      // copies of different lengths; a mostly literal window has little reuse.
      let short=0,long=0;
      for(let j=first;j<last;j++)if(tokens[j]>=256){
        if(tokens[j]>>>16<16)short++;else long++;
      }
      const reuse=Math.min(short,long*3)/(last-first);
      list.push({first,last,n,priority:(bits/n)*Math.sqrt(bits)*(0.25+reuse)});
    }
    first=last;
  }
  return list;
}
class Output {
 constructor(size){this.data=Buffer.alloc(size+8);this.pos=0;}
 write(v,n){
   const j=this.pos>>>3,x=v<<(this.pos&7);
   this.data[j]|=x;this.data[j+1]|=x>>>8;this.data[j+2]|=x>>>16;this.pos+=n;
 }
 copy(input,start,end){
   while(start<end){
     const n=Math.min(15,end-start),j=start>>>3;
     const x=((input[j]|input[j+1]<<8|input[j+2]<<16)>>>(start&7))&((1<<n)-1);
     this.write(x,n);start+=n;
   }
 }
}
export function refine(raw,stream,mode='both',budget=220000){
 if(stream.length<8192 || stream.length>750000)return {stream};
 const packed=stream.subarray(2,-4),tape=parseDeflate(packed,true);
 if(!tape || !tape.blocks.length)return {stream};
 const tokens=parseTokens(tape,raw),chosen=new Map(),all=[];
 if(mode!=='split'){
   for(const block of tape.blocks)for(const w of windows(tape,block,tokens))all.push({...w,block});
   all.sort((a,b)=>b.priority-a.priority||a.first-b.first);
   let used=0;
   for(const w of all){
     if(used+w.n>budget)continue;
     const list=chosen.get(w.block)??[];list.push(w);chosen.set(w.block,list);used+=w.n;
   }
 }
 const output=new Output(packed.length);let rebuilt=0,split=0,spent=0;
 for(let j=0;j<tape.blocks.length;j++){
   const b=tape.blocks[j],last=j===tape.blocks.length-1,seed=tokens.subarray(b.begin,b.stop);
   let best={bits:b.end-b.header};
   if(mode!=='dense'){
     const s=splitPlan(seed);if(s.bits<best.bits)best=s;
   }
   const spans=chosen.get(b);
   if(spans){
     spans.sort((a,b)=>a.first-b.first);
     const merged=[];let cursor=b.begin;
     // Adjacent selected windows share a dictionary and a pricing model.
     // Coalesce bounded runs so their 32 KiB prefix index is built once.
     const regions=[];
     for(const w of spans){
       const prev=regions.at(-1);
       if(prev && prev.last===w.first && prev.n+w.n<=98304){
         prev.last=w.last;prev.n+=w.n;
       }else regions.push({...w});
     }
     for(const w of regions){
       for(;cursor<w.first;cursor++)merged.push(tokens[cursor]);
       const seq=rebuildWindow(raw,tape,b,w.first,w.last);
       for(const t of seq)merged.push(t);
       cursor=w.last;spent+=w.n;
     }
     for(;cursor<b.stop;cursor++)merged.push(tokens[cursor]);
     const plan=mode==='dense'?{tokens:merged,cut:0,bits:tokenBits(merged,0,merged.length)}:splitPlan(merged);
     if(plan.bits<best.bits){best=plan;rebuilt++;}
   }
   if(!best.tokens){output.copy(packed,b.header,b.end);continue;}
   const at=output.pos;
   if(best.cut){emitBlock(output,best.tokens,0,best.cut,false);split++;}
   emitBlock(output,best.tokens,best.cut,best.tokens.length,last);
   if(output.pos-at!==best.bits)throw Error('Block bit count mismatch');
 }
 const out=Buffer.concat([stream.subarray(0,2),output.data.subarray(0,Math.ceil(output.pos/8)),stream.subarray(-4)]);
 return {stream:out.length<stream.length?out:stream,spent,rebuilt,split};
}
