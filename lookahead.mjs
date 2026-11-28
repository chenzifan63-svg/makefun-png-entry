import {deflateRawSync} from 'node:zlib';
import {stripeBits} from './phrase-graph.mjs';

// Repair a bounded group of row filters in context. Evaluate both the
// replacement and its effect on the following, already chosen residuals.
export function repairPath(raw,getRows,stride,height,stream) {
  const rates=stripeBits(raw,stream,stride);
  if(!rates) return null;
  const out=Buffer.from(raw);
  let edits=0;
  for(const [rows,backward] of [[4,false],[1,true]]){
    const groups=[];
    for(let y=0;y<height;y+=rows){
      const last=Math.min(height,y+rows);
      let bits=0;
      for(let r=y;r<last;r++)bits+=rates[r];
      if(bits>70*rows)groups.push({y,last,bits});
    }
    groups.sort((a,b)=>b.bits-a.bits||a.y-b.y);
    // More costly rows justify testing a local change. Row count rather
    // than elapsed time bounds both sweeps on an unknown input.
    const picked=groups.slice(0,backward?180:100);
    picked.sort((a,b)=>backward?b.y-a.y:a.y-b.y);
    for(const {y,last} of picked){
      const at=y*stride,end=last*stride;
      const next=Math.min(out.length,end+3*stride);
      const dict=out.subarray(Math.max(0,at-24576),at);
      const sample=Buffer.from(out.subarray(at,next)), original=sample.subarray(0,end-at);
      const rows=getRows(y,last);
      const cost=()=>deflateRawSync(sample,{dictionary:dict,level:6,memLevel:7,chunkSize:4096}).length;
      let best=cost(),winner=-1;
      for(let t=0;t<5;t++){
        const candidate=rows[t];
        if(candidate.equals(out.subarray(at,end)))continue;
        candidate.copy(original);
        const bytes=cost();
        if(bytes+1<best){best=bytes;winner=t;}
      }
      if(winner>=0){rows[winner].copy(out,at);edits++;}
    }
  }
  return edits?out:null;
}

// A small reusable workspace holds the five residual choices for this group.
// Longer-lived full-image filter sheets are released before the R6 encoding.
export function residualRows(pixels,stride,ch) {
  const pool=Array.from({length:5},()=>Buffer.allocUnsafe(4*stride));
  const n=stride-1;
  return (first,last)=>{
    for(let y=first;y<last;y++){
      const src=y*n,at=(y-first)*stride;
      for(let t=0;t<5;t++)pool[t][at]=t;
      for(let j=0;j<n;j++){
        const x=pixels[src+j],a=j>=ch?pixels[src+j-ch]:0,b=y?pixels[src+j-n]:0;
        const c=y&&j>=ch?pixels[src+j-n-ch]:0;
        const p=a+b-c,da=Math.abs(p-a),db=Math.abs(p-b),dc=Math.abs(p-c);
        const index=at+j+1;
        pool[0][index]=x;pool[1][index]=x-a;pool[2][index]=x-b;
        pool[3][index]=x-((a+b)>>>1);
        pool[4][index]=x-(da<=db&&da<=dc?a:db<=dc?b:c);
      }
    }
    return pool.map(b=>b.subarray(0,(last-first)*stride));
  };
}
