// Dense local parsing over a bounded raw interval. A bounded binary search tree
// samples earlier suffixes in lexicographic order inside the legal window.
const lb=[3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,83,99,115,131,163,195,227,258,259];
const db=[1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577,32769];
const dc=new Uint8Array(32769);
for(let c=0;c<30;c++)dc.fill(c,db[c],db[c+1]);

function localMatches(raw,origin,from,to,distWidths){
  const n=to-from,span=to-origin,offset=from-origin;
  const extent=new Uint16Array(n*4),delta=new Uint16Array(n*4);
  const left=new Int32Array(span).fill(-1),right=new Int32Array(span).fill(-1);
  const head=new Int32Array(65536).fill(-1),run=new Uint16Array(span+1);
  const price=Float64Array.from({length:30},(_,i)=>(distWidths[i]||14)+Math.max(0,(i>>1)-1));
  const lens=new Uint16Array(30),dists=new Uint16Array(30),front=new Uint8Array(30);
  const data=raw.subarray(origin,to);
  for(let i=span-1;i>=0;i--)run[i]=data[i]===data[i+1]?Math.min(520,run[i+1]+1):1;
  for(let i=0;i+2<span;i++){
    const cap=Math.min(258,span-i),collect=i>=offset, base=(i-offset)*4;
    if(run[i]>=258 && i && data[i-1]===data[i]){
      if(collect){extent[base]=258;delta[base]=1;} continue;
    }
    const h3=(data[i]<<16)|(data[i+1]<<8)|data[i+2];
    const h=Math.imul(h3^(h3>>>11),0x9e3779b1)>>>16;
    let q=head[h];head[h]=i;
    if(collect)lens.fill(0);
    // less and greater are the two unfinished links of the split tree;
    // nonnegative links are left children, complemented links right children.
    let less=i,greater=~i,lo=0,hi=0;
    function set(link,value){if(link>=0)left[link]=value;else right[~link]=value;}
    for(let depth=0;depth<40&&q>=0&&i-q<=32768;depth++){
      let len=Math.min(lo,hi);
      if(len===0 && data[i]===data[q])len=Math.min(run[i],run[q],cap);
      while(len<cap && data[i+len]===data[q+len])len++;
      if(collect && len>=3){
        const d=i-q,c=price[dc[d]];
        if(len>lens[c] || (len===lens[c]&&d<dists[c])){lens[c]=len;dists[c]=d;}
      }
      if(len===cap){set(less,left[q]);set(greater,right[q]);less=greater=null;break;}
      if(data[q+len]<data[i+len]){set(less,q);less=~q;q=right[q];lo=len;}
      else {set(greater,q);greater=q;q=left[q];hi=len;}
    }
    if(less!==null){set(less,-1);set(greater,-1);}
    if(!collect)continue;
    let k=0,best=2;
    for(let c=1;c<lens.length;c++)if(lens[c]>best){best=lens[c];front[k++]=c;}
    while(k>4){
      let drop=0,loss=Infinity;
      for(let j=0;j<k-1;j++){
        const v=(lens[front[j]]-(j?lens[front[j-1]]:2))*(front[j+1]-front[j]);
        if(v<loss){loss=v;drop=j;}
      }
      front.copyWithin(drop,drop+1,k);k--;
    }
    for(let j=0;j<k;j++){extent[base+j]=lens[front[j]];delta[base+j]=dists[front[j]];}
  }
  return {extent,delta,price,run:run.subarray(offset)};
}

export function rebuildWindow(raw,tape,block,first,last){
 const from=tape.start[first],to=tape.start[last],n=to-from;
 const {extent,delta,price,run}=localMatches(raw,Math.max(0,from-32768),from,to,block.dist.widths);
 const dp=new Float64Array(n+1),take=new Uint32Array(n);
 const jump=Array.from({length:6},()=>new Uint8Array(n+1));
 const lc=Float64Array.from({length:29},(_,k)=>(block.lit.widths[257+k]||14)+(k<8||k===28?0:(k>>2)-1));
 let token=last-1;
 for(let i=n-1;i>=0;i--){
   const x=from+i;
   while(tape.start[token]>x)token--;
   const d0=tape.distance[token],l0=tape.start[token+1]-x;
   let best=dp[i+1]+(block.lit.widths[raw[x]]||14),choice=0;
   for(let e=-1;e<4;e++){
     const d=e<0?d0:delta[4*i+e],l=e<0?l0:extent[4*i+e];
     if(!d){if(e>=0)break;continue;}
     if(l<3)continue;
     const costD=price[dc[d]];
     if(l===258 && d===1 && run[i]>=516){
       const cost=dp[i+258]+lc[28]+costD;
       if(cost<best){best=cost;choice=(258<<16)|d;}
       continue;
     }
     for(let c=0;c<29 && lb[c]<=l;c++){
       const a=i+lb[c],b=i+Math.min(l,lb[c+1]-1),shift=31-Math.clz32(b-a+1);
       const end=b-(1<<shift)+1,u=a+jump[shift][a],v=end+jump[shift][end];
       const pos=dp[u]<=dp[v]?u:v,cost=dp[pos]+lc[c]+costD;
       if(cost<best){best=cost;choice=((pos-i)<<16)|d;}
     }
   }
   dp[i]=best;take[i]=choice;
   for(let k=1;k<6;k++){const mid=i+(1<<(k-1)),a=i+jump[k-1][i],b=mid<=n?mid+jump[k-1][mid]:a;jump[k][i]=(dp[a]<=dp[b]?a:b)-i;}
 }
 const out=[];
 for(let i=0;i<n;){const t=take[i];if(t){out.push(t);i+=t>>>16;}else out.push(raw[from+i++]);}
 return out;
}
