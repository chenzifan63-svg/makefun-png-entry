// RFC 1951 back-reference distance classes and explicit extra bits.
const baseDistance=[1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577];
const distanceClass=new Uint8Array(32769);
for(let k=0;k<30;k++)distanceClass.fill(k,baseDistance[k],baseDistance[k+1]??32769);
const extraBits=baseDistance.map((_,k)=>Math.max(0,(k>>1)-1));
// An earlier copy can start inside a common plateau yet end in a distinctive
// feature. Hash the trailing bytes at a phrase boundary and extend an earlier
// equal suffix to the left; then use any remaining length to extend right.
function backwardCopies(data,queries){
  const n=data.length,found=new Uint32Array(n);
  const head=new Int32Array(65536).fill(-1),prev=new Int32Array(32768);
  for(let end=3;end<n;end++){
    const word=data[end]|data[end-1]<<8|data[end-2]<<16|data[end-3]<<24;
    const h=Math.imul(word^(word>>>16),0x85ebca6b)>>>16;
    let src=head[h];
    if((queries[end]||queries[end+1]) &&
       !(data[end]===data[end-1] && data[end]===data[end-2])){
      let longest=3;
      for(let trial=0;trial<16 && src>=0 && end-src<=32768;trial++,src=prev[src&32767]){
        const cap=Math.min(258,src+1);
        if(cap<=longest || data[src-longest]!==data[end-longest])continue;
        let len=0;
        while(len<cap && data[src-len]===data[end-len])len++;
        if(len<=longest)continue;
        longest=len;
        const start=end-len+1,d=end-src;
        for(let j=1;len<258 && end+j<n && data[src+j]===data[end+j];j++)len++;
        const old=found[start];
        if(len>old>>>16 || (len===old>>>16 && d<(old&65535))){
          found[start]=(len<<16)|d;
        }
        if(longest===258)break;
      }
    }
    prev[end&32767]=head[h];head[h]=end;
  }
  return found;
}

// Search only around phrase boundaries, but index every possible source byte.
// Three-byte chains target short nearby copies. The second key starts at the
// end of the leading constant run to distinguish edges after long flat spans.
export function buildIndex(data, parses, windows) {
  const n=data.length, queries=new Uint8Array(n);
  for(const tape of parses) {
    for(let j=0;j<tape.distance.length;j++){
      const p=tape.start[j], length=tape.start[j+1]-p;
      queries[p]=1;
      if(length>2 && length<258){queries[p+1]=1;queries[p+length-1]=1;}
    }
  }
  const backward=backwardCopies(data,queries);
  for(let p=0;p<n;p++)if(backward[p])queries[p]=1;
  let count=0;
  for(const q of queries)count+=q;
  const knots=new Int32Array(count), lens=new Uint16Array(count*4), dists=new Uint16Array(count*4);
  const run=new Uint16Array(n+1);
  for(let p=n-1;p>=0;p--)run[p]=data[p]===data[p+1]?Math.min(run[p+1]+1,258):1;
  const shortHead=new Int32Array(65536).fill(-1), longHead=new Int32Array(131072).fill(-1);
  const shortPrev=new Int32Array(32768),longPrev=new Int32Array(32768);
  const bestLen=new Uint16Array(29),bestDist=new Uint16Array(29);
  const frontier=new Uint8Array(29),prices=new Uint8Array(30);
  const blocks=parses[0].blocks;
  let blockIndex=0,pricedUntil=0;
  const donorIndex=new Int32Array(parses.length);
  const oldLimit=new Int32Array(parses.length), oldDistance=new Int32Array(parses.length);
  let used=0, totalEdges=0, window=0;
  for(let p=0;p+2<n;p++){
    const r=run[p],cap=Math.min(258,n-p);
    const trip=(data[p]<<16)|(data[p+1]<<8)|data[p+2];
    const shortKey=Math.imul(trip^(trip>>>11),0x9e3779b1)>>>16;
    const q=p+(r>=4?r:0);
    const word=(data[q]|data[q+1]<<8|data[q+3]<<16|data[q+5]<<24);
    const mix=Math.imul(trip^r,0x85ebca6b)^Math.imul(word,0xc2b2ae35)^(data[q+8]<<8);
    const longKey=Math.imul(mix^(mix>>>16),0x9e3779b1)>>>15;
    const ring=p&32767;
    while(windows && window<windows.length && windows[window].to<=p)window++;
    if(queries[p] && (!windows || (window<windows.length && p>=windows[window].from))){
      for(let k=0;k<parses.length;k++){
        const t=parses[k];
        while(t.start[donorIndex[k]+1]<=p)donorIndex[k]++;
        oldLimit[k]=t.start[donorIndex[k]+1]-p;oldDistance[k]=t.distance[donorIndex[k]];
      }
      if(p>=pricedUntil){
        while(blockIndex+1<blocks.length && blocks[blockIndex].to<=p)blockIndex++;
        const block=blocks[blockIndex];
        for(let k=0;k<30;k++)prices[k]=(block.dist.widths[k]||15)+extraBits[k];
        pricedUntil=block.to;
      }
      bestLen.fill(0);
      for(let which=0;which<2;which++){
        const prev=which?longPrev:shortPrev,windowSize=which?32768:1536,probes=which?32:24;
        let src=which?longHead[longKey]:shortHead[shortKey];
        for(let t=0;t<probes && src>=0 && p-src<=windowSize;t++,src=prev[src&32767]){
          if(data[src]!==data[p]||data[src+1]!==data[p+1]||data[src+2]!==data[p+2])continue;
          const d=p-src,group=prices[distanceClass[d]];
          if(bestLen[group]===cap)continue;
          let len=Math.min(r,run[src],cap);
          if(r===run[src] && len<cap){
            while(len<cap && data[src+len]===data[p+len])len++;
          }
          if(len<3||len<bestLen[group]||(len===bestLen[group]&&d>=bestDist[group]))continue;
          let old=false;
          for(let k=0;k<parses.length;k++)if(oldDistance[k]===d&&oldLimit[k]>=len){old=true;break;}
          if(old)continue;
          bestLen[group]=len;bestDist[group]=d;
        }
      }
      const reverse=backward[p];
      if(reverse){
        const len=reverse>>>16,d=reverse&65535,c=prices[distanceClass[d]];
        let covered=false;
        for(let k=0;k<parses.length;k++)if(oldDistance[k]===d&&oldLimit[k]>=len){covered=true;break;}
        if(!covered && (len>bestLen[c] || (len===bestLen[c] && d<bestDist[c]))){
          bestLen[c]=len;bestDist[c]=d;
        }
      }
      // For a fixed length any strictly more expensive distance is dominated.
      // Retain a bounded envelope of length versus current code price.
      let slots=0,extent=2;
      for(let c=1;c<bestLen.length;c++)if(bestLen[c]>extent){
        extent=bestLen[c];frontier[slots++]=c;
      }
      while(slots>4){
        let drop=0,smallest=Infinity;
        for(let j=0;j<slots-1;j++){
          const cost=frontier[j],prevExtent=j?bestLen[frontier[j-1]]:2;
          const loss=(bestLen[cost]-prevExtent)*(frontier[j+1]-cost);
          if(loss<smallest){smallest=loss;drop=j;}
        }
        frontier.copyWithin(drop,drop+1,slots);slots--;
      }
      if(slots){
        for(let j=0;j<slots;j++){
          const c=frontier[j],at=4*used+j;lens[at]=bestLen[c];dists[at]=bestDist[c];
        }
        knots[used++]=p;totalEdges+=slots;
      }
    }
    shortPrev[ring]=shortHead[shortKey];shortHead[shortKey]=p;
    longPrev[ring]=longHead[longKey];longHead[longKey]=p;
  }
  return {knots:knots.subarray(0,used),lens,dists,totalEdges};
}
