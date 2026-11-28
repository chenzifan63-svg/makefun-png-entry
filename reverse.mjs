import {deflateRawSync,constants} from 'node:zlib';
import {Bits,emitBlock,frequencies,huffmanWidths} from './deflate.mjs';
import {parseDeflate,parseTokens,solveOnTapes,pathTokens,tokenBits} from './phrase-graph.mjs';
import {copyBits} from './codebook.mjs';

// A backward LZ copy proves equality between two forward intervals. At the
// later interval it becomes a legal forward dictionary copy at the same distance.
// Construct a disjoint tape once so all block/codebook trials can reuse it.
function mirrorTape(back,size){
  const longest=new Uint16Array(size),distance=new Uint16Array(size);
  for(let j=0;j<back.distance.length;j++){
    const d=back.distance[j];if(!d)continue;
    const at=size-back.start[j+1]+d,len=back.start[j+1]-back.start[j];
    if(len>longest[at] || (len===longest[at] && d<distance[at])){
      longest[at]=len;distance[at]=d;
    }
  }
  // Allow a later, much longer overlapping copy to displace a short one.
  const starts=[],ds=[];
  let x=0;
  while(x<size){
    const n=longest[x];
    if(n<3){
      const begin=x++;while(x<size && !longest[x])x++;
      starts.push(begin);ds.push(0);continue;
    }
    let stop=x+n;
    for(let k=x+1;k<stop;k++){
      if(longest[k]>stop-k+4 && k>=x+3){stop=k;break;}
    }
    starts.push(x);ds.push(distance[x]);x=stop;
  }
  starts.push(size);
  return {start:Int32Array.from(starts),distance:Uint16Array.from(ds)};
}
function model(freq,incumbent,prior){
  const widths=huffmanWidths(freq,15);
  return {widths:Array.from(widths,(v,i)=>{
    if(!v)return incumbent[i]||prior;
    return v;
  })};
}
function fit(raw,b,donors,seed,prior){
  const [lf,df]=frequencies(seed,0,seed.length);
  const priced={from:b.from,to:b.to,lit:model(lf,b.lit.widths,prior),dist:model(df,b.dist.widths,prior)};
  return pathTokens(solveOnTapes(priced,donors,raw),raw);
}
function bestCut(tokens){
  let bits=tokenBits(tokens,0,tokens.length),cut=0;
  if(tokens.length>450){
    for(let i=1;i<=7;i++){
      const at=Math.floor(i*tokens.length/8);
      const sum=tokenBits(tokens,0,at)+tokenBits(tokens,at,tokens.length);
      if(sum<bits){bits=sum;cut=at;}
    }
  }
  return {bits,cut,tokens};
}
export function rebuild(raw,stream,{budget=100000,reverse=true}={}){
  if(raw.length>4500000 || stream.length>700000)return {stream};
  const packed=stream.subarray(2,-4),base=parseDeflate(packed,true);
  if(!base || !base.distance.length)return {stream};
  const forward=parseDeflate(deflateRawSync(raw,{level:9,memLevel:9,strategy:constants.Z_FILTERED}),false);
  const donors=[base,forward];
  if(reverse){
    const reversed=Buffer.from(raw).reverse();
    const back=parseDeflate(deflateRawSync(reversed,{level:7,memLevel:9}),false);
    donors.push(mirrorTape(back,raw.length));
  }
  const tokens=parseTokens(base,raw);
  // Prioritise transmitted bits per token and blocks with both shorter and longer copies.
  const ranks=base.blocks.map(b=>{
    let short=0,long=0;
    for(let j=b.begin;j<b.stop;j++)if(base.distance[j]){
      if(base.start[j+1]-base.start[j]<16)short++;else long++;
    }
    const count=b.stop-b.begin;
    return {b,count,value:(b.end-b.header)/Math.max(1,count)*(0.5+Math.min(short,2*long)/Math.max(1,count))};
  }).sort((a,b)=>b.value-a.value||a.b.begin-b.b.begin);
  const chosen=new Set();let used=0;
  for(const r of ranks)if(r.count>=32 && used+r.count<=budget){chosen.add(r.b);used+=r.count;}
  const output=new Bits();let wins=0,splits=0;
  for(let j=0;j<base.blocks.length;j++){
    const b=base.blocks[j],last=j+1===base.blocks.length;
    let bits=b.end-b.header,best=null;
    if(chosen.has(b)){
      const seed=tokens.subarray(b.begin,b.stop),first=fit(raw,b,donors,seed,11);
      const a=bestCut(first);if(a.bits<bits){best=a;bits=a.bits;}
      // Reprice the same graph from the new symbol mix. Split candidates
      // compete on bits including complete headers and end-of-block symbols.
      const second=fit(raw,b,donors,first,9);
      const c=bestCut(second);if(c.bits<bits){best=c;bits=c.bits;}
    }
    if(!best){copyBits(output,packed,b.header,b.end);continue;}
    wins++;
    if(best.cut){emitBlock(output,best.tokens,0,best.cut,false);splits++;}
    emitBlock(output,best.tokens,best.cut,best.tokens.length,last);
  }
  const bytes=output.finish();
  return {stream:bytes.length<packed.length?Buffer.concat([stream.subarray(0,2),bytes,stream.subarray(-4)]):stream,wins,splits,used};
}
