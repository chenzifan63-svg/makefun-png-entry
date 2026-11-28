import {deflateRawSync} from 'node:zlib';

// Anchor decisions at row-run boundaries. Compare arbitrary combinations of
// one, two or four consecutive units against a fixed dictionary reference.
// Repeated rows and nonrepeated rows can have different predictors in one policy.
export function groupPath(raw,sheets,pixels,stride,h){
  if(h<12)return null;
  const width=stride-1,repeats=new Uint8Array(h);
  for(let y=1;y<h;y++)repeats[y]=Number(pixels.subarray(y*width,(y+1)*width).equals(pixels.subarray((y-1)*width,y*width)));
  const cuts=[0];
  for(let y=1;y<h;y++){
    const length=y-cuts.at(-1);
    if(length>=20 || (length>=5 && repeats[y-1]&&!repeats[y]))cuts.push(y);
  }
  cuts.push(h);
  const policies=[raw,...sheets],n=cuts.length;
  for(const t of [0,1,4]){
    const p=Buffer.from(sheets[t]);
    for(let y=1;y<h;y++)if(repeats[y])sheets[2].copy(p,y*stride,y*stride,(y+1)*stride);
    policies.push(p);
  }
  const dp=new Float64Array(n),next=new Uint16Array(n),use=new Uint8Array(n);
  for(let i=n-2;i>=0;i--){
    const start=cuts[i]*stride,dict=raw.subarray(Math.max(0,start-24576),start);
    dp[i]=Infinity;
    for(const units of [1,2,4]){
      const j=i+units;if(j>=n)continue;
      const end=cuts[j]*stride;
      const seen=[];
      for(let k=0;k<policies.length;k++){
        const area=policies[k].subarray(start,end);
        if(seen.some(prior=>prior.equals(area)))continue;
        seen.push(area);
        const size=deflateRawSync(area,{level:5,memLevel:7,dictionary:dict}).length;
        const value=size+dp[j];
        if(value<dp[i]){dp[i]=value;use[i]=k;next[i]=j;}
      }
    }
  }
  const out=Buffer.allocUnsafe(raw.length);
  for(let i=0;i<n-1;i=next[i]){
    const lo=cuts[i]*stride,hi=cuts[next[i]]*stride;
    policies[use[i]].copy(out,lo,lo,hi);
  }
  return out.equals(raw)?null:out;
}
