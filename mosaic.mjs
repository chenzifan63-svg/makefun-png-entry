import {Bits,emitBlock} from './deflate.mjs';
import {parseDeflate,tokenBits} from './phrase-graph.mjs';
import {copyBits} from './codebook.mjs';

function upper(a,x){
  let lo=0,hi=a.length;
  while(lo<hi){const m=(lo+hi)>>>1;if(a[m]<=x)lo=m+1;else hi=m;}
  return lo;
}
function material(raw,z){
  const bytes=z.subarray(2,-4),t=parseDeflate(bytes,true);
  return t?{raw,z,bytes,t,ends:t.blocks.map(b=>b.to)}:null;
}
function cutsFor(a,b,stride){
  const n=a.raw.length,points=new Set();
  for(const p of [a,b])for(const block of p.t.blocks){
    const x=block.to;if(!x||x>=n)continue;
    const row=Math.floor(x/stride)*stride;
    // A switch inside a row is legal only when both filtered rows agree.
    points.add(x===row||a.raw.subarray(row,row+stride).equals(b.raw.subarray(row,row+stride))?x:Math.round(x/stride)*stride);
  }
  // Add row seams to expose local wins inside very large DEFLATE blocks.
  const step=Math.max(8,Math.ceil(n/stride/24));
  for(let x=step*stride;x<n;x+=step*stride)points.add(x);
  const sorted=[...points].filter(x=>x>0&&x<n).sort((x,y)=>x-y),cuts=[0];
  const spacing=Math.max(4096,Math.ceil(n/48));
  for(const x of sorted)if(x-cuts.at(-1)>=spacing && n-x>=spacing/3)cuts.push(x);
  cuts.push(n);return cuts;
}
// A switch affects only copies reading across this seam. Mark exactly those
// whose source bytes differ. Their still-valid subcopies can survive.
function crossings(target,previous,cut){
  const {t,raw}=target,bad=new Set();
  if(!cut||raw.subarray(Math.max(0,cut-32768),cut).equals(previous.raw.subarray(Math.max(0,cut-32768),cut)))return bad;
  for(let j=Math.max(0,upper(t.start,cut)-1);j<t.distance.length&&t.start[j]<cut+32768;j++){
    const d=t.distance[j],x=Math.max(cut,t.start[j]),q=x-d;
    if(!d||q>=cut)continue;
    const end=Math.min(cut,t.start[j+1]-d);
    if(!raw.subarray(q,end).equals(previous.raw.subarray(q,end)))bad.add(j);
  }
  return bad;
}
function fragment(p,other,lo,hi,seam,bad){
  const tokens=[],t=p.t,start=t.start;
  const append=(a,b,d)=>{
    if(d&&b-a>=3)tokens.push(((b-a)<<16)|d);
    else for(let x=a;x<b;x++)tokens.push(p.raw[x]);
  };
  for(let j=upper(start,lo)-1;start[j]<hi;j++){
    const x=Math.max(start[j],lo),end=Math.min(start[j+1],hi),d=t.distance[j];
    if(!bad.has(j)){append(x,end,d);continue;}
    let a=x;
    while(a<end){
      const valid=a-d>=seam||p.raw[a-d]===other.raw[a-d];
      let b=a+1;
      while(b<end&&(b-d>=seam||p.raw[b-d]===other.raw[b-d])===valid)b++;
      append(a,b,valid?d:0);a=b;
    }
  }
  return tokens;
}
function adler(raw){
  let a=1,b=0;
  for(let i=0;i<raw.length;){const end=Math.min(i+5552,raw.length);while(i<end){a+=raw[i++];b+=a;}a%=65521;b%=65521;}
  return ((b<<16)|a)>>>0;
}
export function mosaic(firstRaw,firstZ,secondRaw,secondZ,stride){
  const baseline=firstZ.length<=secondZ.length?{stream:firstZ,raw:firstRaw}:{stream:secondZ,raw:secondRaw};
  if(firstRaw.length!==secondRaw.length||!firstRaw.length)return baseline;
  const paths=[material(firstRaw,firstZ),material(secondRaw,secondZ)];
  if(paths.some(p=>!p))return baseline;
  const cuts=cutsFor(...paths,stride),n=cuts.length;
  const invalid=paths.map((p,s)=>cuts.map(x=>crossings(p,paths[1-s],x)));
  const broken=invalid.map((list,s)=>list.map(set=>{
    const blocks=new Set();
    for(const j of set)blocks.add(upper(paths[s].ends,paths[s].t.start[j]));
    return blocks;
  }));
  const cache=new Map();
  function cost(s,i,j,writer=null){
    const p=paths[s],lo=cuts[i],hi=cuts[j],bad=invalid[s][i],blocks=p.t.blocks;
    let bits=0;
    for(let k=upper(p.ends,lo);k<blocks.length && blocks[k].from<hi;k++){
      const b=blocks[k],a=Math.max(b.from,lo),e=Math.min(b.to,hi);
      const repair=broken[s][i].has(k),last=e===firstRaw.length;
      if(!repair && a===b.from && e===b.to){
        bits+=b.end-b.header;
        if(writer){writer.write(last?1:0,1);copyBits(writer,p.bytes,b.header+1,b.end);}
        continue;
      }
      const key=s+','+a+','+e+','+(repair?i:-1);
      let value=cache.get(key);
      if(writer || value===undefined){
        const seq=fragment(p,paths[1-s],a,e,lo,bad);
        if(writer)emitBlock(writer,seq,0,seq.length,last);
        if(value===undefined){value=tokenBits(seq,0,seq.length);cache.set(key,value);}
      }
      bits+=value;
    }
    return bits;
  }

  // Try several seam credits only to propose paths. Their real cost is
  // determined afterward by measuring one shared table or two separate tables.
  const seen=new Set();let best=baseline;
  for(const credit of [0,160,480]){
    const score=Array.from({length:n},()=>[Infinity,Infinity]),parent=Array.from({length:n},()=>[-1,-1]);
    score[0]=[0,0];
    for(let i=0;i<n-1;i++)for(let j=i+1;j<n;j++){
      if(i && j<n-1 && cuts[j]-cuts[i]<32768)continue;
      for(let s=0;s<2;s++){
        const v=score[i][1-s]+cost(s,i,j)-(i?credit:0);
        if(v<score[j][s]){score[j][s]=v;parent[j][s]=i;}
      }
    }
    let j=n-1,s=score[j][0]<=score[j][1]?0:1;
    const path=[];
    while(j){const i=parent[j][s];path.push({s,i,j});j=i;s=1-s;}
    if(path.length===1)continue;
    path.reverse();
    const key=path.map(x=>x.s+'@'+x.i).join(',');
    if(seen.has(key))continue;seen.add(key);
    const pieces=[];
    for(const {s,i,j} of path){
      const p=paths[s],lo=cuts[i],hi=cuts[j],bad=invalid[s][i];
      for(let k=upper(p.ends,lo);k<p.t.blocks.length && p.t.blocks[k].from<hi;k++){
        const b=p.t.blocks[k],a=Math.max(lo,b.from),e=Math.min(hi,b.to);
        const intact=!broken[s][i].has(k)&&a===b.from&&e===b.to;
        const piece={s,a,e,b,intact,i,seq:null,bits:0};
        if(intact)piece.bits=b.end-b.header;
        else{
          piece.seq=fragment(p,paths[1-s],a,e,lo,bad);
          piece.bits=tokenBits(piece.seq,0,piece.seq.length);
        }
        pieces.push(piece);
      }
    }
    function sequence(x){
      return x.seq??=fragment(paths[x.s],paths[1-x.s],x.a,x.e,cuts[x.i],invalid[x.s][x.i]);
    }
    const dp=new Float64Array(pieces.length+1),choice=[];
    for(let k=pieces.length-1;k>=0;k--){
      const a=pieces[k];dp[k]=a.bits+dp[k+1];choice[k]=null;
      if(k+1===pieces.length||a.s===pieces[k+1].s)continue;
      const left=sequence(a),both=left.concat(sequence(pieces[k+1]));
      let price=tokenBits(both,0,both.length),cut=0;
      for(const dx of [-192,-64,64,192]){
        const mid=left.length+dx;if(mid<=16||mid>=both.length-16)continue;
        const q=tokenBits(both,0,mid)+tokenBits(both,mid,both.length);
        if(q<price){price=q;cut=mid;}
      }
      if(price+dp[k+2]<dp[k]){dp[k]=price+dp[k+2];choice[k]={both,cut};}
    }
    if(Math.ceil(dp[0]/8)+6>=best.stream.length)continue;
    const writer=new Bits();
    let joint=0;
    for(let k=0;k<pieces.length;){
      const pair=choice[k],a=pieces[k];
      if(pair){
        const {both,cut}=pair;k+=2;joint++;
        if(cut)emitBlock(writer,both,0,cut,false);
        emitBlock(writer,both,cut,both.length,k===pieces.length);
      }else{
        k++;
        if(a.intact){writer.write(k===pieces.length?1:0,1);copyBits(writer,paths[a.s].bytes,a.b.header+1,a.b.end);}
        else emitBlock(writer,a.seq,0,a.seq.length,k===pieces.length);
      }
    }
    const bytes=writer.finish();
    if(bytes.length!==Math.ceil(dp[0]/8))throw Error('Mosaic bit estimate mismatch');
    const out=Buffer.allocUnsafe(firstRaw.length);
    for(const x of path)paths[x.s].raw.copy(out,cuts[x.i],cuts[x.i],cuts[x.j]);
    const tail=Buffer.alloc(4);tail.writeUInt32BE(adler(out));
    best={raw:out,stream:Buffer.concat([firstZ.subarray(0,2),bytes,tail]),switches:path.length-1,joint};
  }
  return best;
}
