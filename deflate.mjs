// Independently implemented RFC 1951 encoder. All search bounds are deterministic.
const bl=[3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,83,99,115,131,163,195,227,258,259];
const el=bl.slice(0,-1).map((_,i)=>i<8||i===28?0:(i>>2)-1);
const bd=[1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577,32769];
const ed=bd.slice(0,-1).map((_,i)=>i<4?0:(i>>1)-1);
const lc=new Uint8Array(259), dc=new Uint8Array(32769);
for(let i=0;i<29;i++)lc.fill(i,bl[i],bl[i+1]);
for(let i=0;i<30;i++)dc.fill(i,bd[i],bd[i+1]);
const order=[16,17,18,0,8,7,9,6,10,5,11,4,12,3,13,2,14,1,15];
function lengths(freq,cap){
 const ids=[];for(let i=0;i<freq.length;i++)if(freq[i])ids.push(i);
 if(!ids.length) ids.push(0);
 if(ids.length===1){const r=new Uint8Array(freq.length);r[ids[0]]=1;return r;}
 const count=freq.length, parents=new Int16Array(count+ids.length), weights=new Float64Array(parents.length), lens=new Uint8Array(count);
 let floor=0;
 for(;;){
  for(const i of ids)weights[i]=Math.max(floor,freq[i]);ids.sort((a,b)=>weights[a]-weights[b]||a-b);
  let a=0,b=count,end=count;
  const take=()=> a===ids.length?b++ : b>=end||weights[ids[a]]<=weights[b]?ids[a++]:b++;
  while((ids.length-a)+(end-b)>1){const i=take(),j=take();parents[i]=parents[j]=end;weights[end++]=weights[i]+weights[j];}
  let max=0;for(const i of ids){let d=0,j=i;while(j!==end-1){j=parents[j];d++;}lens[i]=d;if(d>max)max=d;}
  if(max<=cap)return lens;
  floor=floor?floor*2:2;
 }
}
function codes(lens){
 const cnt=new Int32Array(16),next=new Int32Array(16),c=new Uint16Array(lens.length);
 for(const n of lens)if(n)cnt[n]++;for(let n=1;n<16;n++)next[n]=(next[n-1]+cnt[n-1])<<1;
 for(let i=0;i<lens.length;i++){let n=lens[i],v=next[n]++,q=0;for(let j=0;j<n;j++){q=(q<<1)|(v&1);v>>>=1;}c[i]=q;}
 return c;
}
class Bits{
 constructor(){this.buf=Buffer.allocUnsafe(65536);this.p=0;this.v=0;this.b=0;}
 byte(v){if(this.p===this.buf.length){const b=Buffer.allocUnsafe(this.buf.length*2);this.buf.copy(b);this.buf=b;}this.buf[this.p++]=v;}
 write(x,n){this.v|=x<<this.b;this.b+=n;while(this.b>=8){this.byte(this.v);this.v>>>=8;this.b-=8;}}
 finish(){if(this.b)this.byte(this.v);return this.buf.subarray(0,this.p);}
}
function frequencies(tokens,a,b){
 const lit=new Uint32Array(286),dist=new Uint32Array(30);lit[256]=1;
 for(let i=a;i<b;i++){const t=tokens[i];if(t<256){lit[t]++;}else{lit[257+lc[t>>>16]]++;dist[dc[t&65535]]++;}}
 return [lit,dist];
}
function emitBlock(out,tokens,a,b,last){
 const [lf,df]=frequencies(tokens,a,b);const ls=lengths(lf,15),ds=lengths(df,15);
 let nl=286,nd=30;
 while(nl>257&&!ls[nl-1])nl--;while(nd>1&&!ds[nd-1])nd--;
 const hdr=Array.from(ls.subarray(0,nl)).concat(Array.from(ds.subarray(0,nd)));
 const seq=[], extras=[],cf=new Uint16Array(19);
 const rec=(s,e=0)=>{seq.push(s);extras.push(e);cf[s]++;};
 for(let i=0;i<hdr.length;){const x=hdr[i];let end=i+1;while(end<hdr.length&&hdr[end]===x)end++;
  let n=end-i;i=end;if(x===0){while(n>=11){let k=Math.min(138,n);rec(18,k-11);n-=k;}if(n>=3){rec(17,n-3);n=0;}while(n--)rec(0);}
  else{rec(x);n--;while(n>=3){let k=Math.min(6,n);rec(16,k-3);n-=k;}while(n--)rec(x);}
 }
 const cs=lengths(cf,7);let nc=19;while(nc>4&&!cs[order[nc-1]])nc--;
 if(out===null){
   // Identical counts to bit emission, without constructing canonical
   // codes or revisiting every token in the block.
   let bits=17+3*nc;
   for(let i=0;i<19;i++)bits+=cf[i]*(cs[i]+(i===16?2:i===17?3:i===18?7:0));
   for(let i=0;i<286;i++)bits+=lf[i]*(ls[i]+(i>256?el[i-257]:0));
   for(let i=0;i<30;i++)bits+=df[i]*(ds[i]+ed[i]);
   return bits;
 }
 const L=codes(ls),D=codes(ds),C=codes(cs);
 out.write(last?5:4,3);out.write(nl-257,5);out.write(nd-1,5);out.write(nc-4,4);
 for(let i=0;i<nc;i++)out.write(cs[order[i]],3);
 for(let i=0;i<seq.length;i++){const s=seq[i];out.write(C[s],cs[s]);if(s>15)out.write(extras[i],s===16?2:s===17?3:7);}
 for(let i=a;i<b;i++){const t=tokens[i];if(t<256){out.write(L[t],ls[t]);}else{const len=t>>>16,d=t&65535,l=lc[len],k=dc[d];out.write(L[257+l],ls[257+l]);out.write(len-bl[l],el[l]);out.write(D[k],ds[k]);out.write(d-bd[k],ed[k]);}}
 out.write(L[256],ls[256]);
}
// At each position, retain the latest verified prefix representative at ten
// geometric scales. Hash equality only nominates a candidate: the exact
// byte/run comparison below checks its entire match before it becomes a token.
function matches(data,stride,channels){
 const n=data.length,run=new Uint16Array(n+1),vertical=new Uint16Array(n+1),
  period=new Uint16Array(n+1),hash=new Uint32Array(65536),prime=0x9e3779b1,steps=[3,5,8,13,21,34,55,89,144,258],powers=new Uint32Array(259);
 powers[0]=1;for(let k=1;k<259;k++)powers[k]=Math.imul(powers[k-1],prime);
 // The oldest prefix is at most 32 KiB behind and the newest 258 bytes
 // ahead. A ring retains every queried prefix even for very large images.
 for(let i=0;i<Math.min(n,257);i++)hash[i+1]=Math.imul(hash[i],prime)+data[i]+1;
 for(let i=n-1;i>=0;i--){run[i]=i+1<n&&data[i]===data[i+1]?Math.min(65534,run[i+1]+1):1;
  if(channels>1&&i>=channels&&data[i]===data[i-channels])period[i]=Math.min(65534,period[i+1]+1);
  if(i>=stride&&data[i]===data[i-stride])vertical[i]=Math.min(65534,vertical[i+1]+1);}
 const l1=new Uint16Array(n),l2=new Uint16Array(n),d1=new Uint16Array(n),d2=new Uint16Array(n);
 const l3=new Uint16Array(n),d3=new Uint16Array(n),tab=steps.map(()=>new Int32Array(65536)),posv=new Int32Array(13);
 for(let i=0;i<n-2;i++){
  const far=i+257;
  if(far<n)hash[(far+1)&65535]=Math.imul(hash[far&65535],prime)+data[far]+1;
  const cap=Math.min(258,n-i),r=run[i];let cnt=0;
  if(i&&data[i]===data[i-1]&&r>=3){if(r>=cap){l2[i]=cap;d2[i]=1;continue;}posv[cnt++]=i-1;}
  if(period[i]>=cap){l2[i]=cap;d2[i]=channels;continue;}
  if(stride<=32768&&vertical[i]>=3)posv[cnt++]=i-stride;
  const H=hash[i&65535];
  for(let k=0;k<steps.length;k++){const len=steps[k];if(len>cap)break;
   const v=(hash[(i+len)&65535]-Math.imul(H,powers[len]))|0,h=Math.imul(v^(v>>>16),0x85ebca6b)>>>16;
   const tabk=tab[k],q=tabk[h]-1;tabk[h]=i+1;
   if(q<0||q<i-32768)continue;
   if(((hash[(q+len)&65535]-Math.imul(hash[q&65535],powers[len]))>>>0)!==(v>>>0))continue;
   if(!cnt||posv[cnt-1]!==q)posv[cnt++]=q;
  }
  let best=2,near=0,mid=0,bdist=0,ndist=0,mdist=0;
  for(let j=0;j<cnt;j++){const p=posv[j],d=i-p;
   if((d===bdist||d===ndist||d===mdist)&&d)continue;
   if(data[p]!==data[i]||data[p+1]!==data[i+1]||data[p+2]!==data[i+2])continue;
   let len;
   if(d===1)len=Math.min(r,cap);
   else if(d===stride)len=Math.min(vertical[i],cap);
   else {
    len=Math.min(r,run[p],cap);
    if(len===r&&len===run[p]||len<3){len=Math.max(3,len);while(len+4<=cap&&data[p+len]===data[i+len]&&data[p+len+1]===data[i+len+1]&&data[p+len+2]===data[i+len+2]&&data[p+len+3]===data[i+len+3])len+=4;
     while(len<cap&&data[p+len]===data[i+len])len++;}
   }
   if(len<3)continue;
   if(!ndist||d<ndist){ndist=d;near=len;}
   if(d<=1024&&(len>mid||len===mid&&d<mdist)){mid=len;mdist=d;}
   if(len>best||(len===best&&d<bdist)){best=len;bdist=d;}
  }
  if(bdist){l2[i]=best;d2[i]=bdist;}if(ndist!==bdist){l1[i]=near;d1[i]=ndist;}
  if(mdist!==bdist&&mdist!==ndist){l3[i]=mid;d3[i]=mdist;}
 }
 return {l1,l2,d1,d2,l3,d3,run,vertical,period};
}
// Token high 16 bits store actual length, so literals <256 are unambiguous.
function addTok(len,dist){return (len<<16)|dist;}
function hist(ts){
 const f=new Uint32Array(286), d=new Uint32Array(30);
 for(const t of ts){if(t<256)f[t]++;else{f[257+lc[t>>>16]]++;d[dc[t&65535]]++;}}f[256]=1;
 const costs=v=>{let tot=0;for(const n of v)tot+=n;return Float64Array.from(v,n=>Math.max(1,Math.log2((tot+1)/(n||0.35))));};
 return [costs(f),costs(d)];
}
function optimal(data,m,lo,hi,prior){
 const n=hi-lo,{l1,l2,d1,d2,l3,d3,run,vertical}=m;
 const [lit,dd]=hist(prior),costL=Float64Array.from(el,(v,i)=>v+lit[257+i]),costD=Float64Array.from(ed,(v,i)=>v+dd[i]);
 // Chunk-local workspace reused by every backward parse of this image.
 const {dp,taken,ix}=m.work;
 // A range minimum is only queried by the unrestricted match-length branch.
 // Mark pages intersecting such a query before building its sparse table.
 const used=new Uint8Array((n>>>8)+3);
 for(let a=0;a<n;a++){
   if(used[a>>>8] && used[(a>>>8)+1] && used[(a+258)>>>8])continue;
   const i=lo+a,longest=Math.min(l2[i],n-a),d=d2[i];
   if(longest<11)continue;
   if(longest===258 && ((d===1&&run[i]>=520)||(d===m.channels&&m.period[i]>=520)||
      (d===m.stride&&vertical[i]>=520)||(l2[i+1]===258&&d2[i+1]===d&&l2[i+48]===258&&d2[i+48]===d)))continue;
   for(let page=(a+3)>>>8;page<=(a+longest)>>>8;page++)used[page]=1;
 }
 const [,r1,r2,r3,r4,r5]=ix;
 dp[n]=0;
 // Sparse table of range argmins, built right-to-left, used for the 29 piecewise-flat length costs.

 for(const z of ix)z[n]=0;for(let a=n-1;a>=0;a--){
  const i=lo+a, longest=Math.min(l2[i],n-a), distant=d2[i];
  let val=dp[a+1]+lit[data[i]], chosen=0;
  if(longest===258&&((distant===1&&run[i]>=520||distant===m.channels&&m.period[i]>=520)||(distant===m.stride&&vertical[i]>=520)||(l2[i+1]===258&&d2[i+1]===distant&&l2[i+48]===258&&d2[i+48]===distant))){
   const c=dp[a+258]+costL[28]+costD[dc[distant]];if(c<val){val=c;chosen=addTok(258,distant);}
  }else if(longest>=3){
   for(let b=0;b<3;b++){
    const d=b===0?distant:b===1?d1[i]:d3[i],limit=b===0?longest:Math.min(b===1?l1[i]:l3[i],n-a);
    if(!d||limit<3)continue;
    const distCost=costD[dc[d]];
    for(let k=0;k<29&&bl[k]<=limit;k++){
     const start=a+bl[k], stop=a+Math.min(bl[k+1]-1,limit);
     let j=start;
     if(stop>start){const sh=31-Math.clz32(stop-start+1),x=start+ix[sh][start],right=stop-(1<<sh)+1,y=right+ix[sh][right];j=dp[x]<=dp[y]?x:y;}
     const v=dp[j]+costL[k]+distCost;if(v<val){val=v;chosen=addTok(j-a,d);}
    }
   }
  }
  dp[a]=val;taken[a]=chosen;
  if(!used[a>>>8])continue;
  if(a+31<=n){
    const o1=val<=dp[a+1]?0:1;r1[a]=o1;
    const u2=2+r1[a+2],o2=dp[a+o1]<=dp[a+u2]?o1:u2;r2[a]=o2;
    const u3=4+r2[a+4],o3=dp[a+o2]<=dp[a+u3]?o2:u3;r3[a]=o3;
    const u4=8+r3[a+8],o4=dp[a+o3]<=dp[a+u4]?o3:u4;r4[a]=o4;
    const u5=16+r4[a+16];r5[a]=dp[a+o4]<=dp[a+u5]?o4:u5;
  }else{
    for(let t=1;t<=5;t++){const x=a+ix[t-1][a],b=a+(1<<(t-1));const y=b<=n?b+ix[t-1][b]:x;ix[t][a]=(dp[x]<=dp[y]?x:y)-a;}
  }
 }
 const ts=[];for(let a=0;a<n;){const t=taken[a];if(t){ts.push(t);a+=t>>>16;}else{ts.push(data[lo+a]);a++;}}
 return ts;
}
// Minimize modeled total bits over nonuniform candidate boundaries. Entropy
// includes separate literal/length and distance alphabets and a tree header term.
function boundaries(tokens){
  const size=190, limit=30, n=Math.ceil(tokens.length/size),bins=[];
  for(let i=0;i<n;i++){const [lf,df]=frequencies(tokens,i*size,Math.min(tokens.length,(i+1)*size));
    lf[256]=0;const row=[];for(let j=0;j<286;j++)if(lf[j])row.push(j,lf[j]);
    for(let j=0;j<30;j++)if(df[j])row.push(286+j,df[j]);bins.push(row);}
  const f=Float64Array.from({length:size*limit+2},(_,x)=>x?x*Math.log2(x):0);
  const cost=new Float64Array(n+1), next=new Int32Array(n);
  for(let a=n-1;a>=0;a--){const hist=new Uint32Array(316);let ent=0,used=0,num=0,dist=0,best=Infinity;
    for(let b=a;b<Math.min(n,a+limit);b++){
      const row=bins[b];for(let j=0;j<row.length;j+=2){const k=row[j],v=row[j+1],old=hist[k];
        if(old===0)used++;hist[k]+=v;ent+=f[old+v]-f[old];if(k<286)num+=v;else dist+=v;}
      const c=cost[b+1]+f[num]+f[dist]-ent+135+2.7*used;
      if(c<best){best=c;next[a]=b+1;}
    }
    cost[a]=best;
  }
  const ends=[];for(let a=0;a<n;){a=next[a];ends.push(Math.min(tokens.length,a*size));}return ends;
}
function adler(b){let x=1,y=0;for(let i=0;i<b.length;){const end=Math.min(i+5552,b.length);for(;i<end;i++){x+=b[i];y+=x;}x%=65521;y%=65521;}return ((y<<16)|x)>>>0;}
export function optimalDeflate(data,stride,channels=1){
 const m=matches(data,stride,channels);m.stride=stride;m.channels=channels;const all=[];
 const chunk=131072;
 const workspace=Math.min(data.length,chunk+258)+270;
 m.work={dp:new Float64Array(workspace),taken:new Uint32Array(workspace),
   ix:Array.from({length:6},()=>new Uint8Array(workspace))};
 for(let lo=0;lo<data.length;lo+=chunk){const hi=Math.min(lo+chunk,data.length);let ts=[];
  for(let i=lo;i<hi;){const n=Math.min(m.l2[i],hi-i);if(n>=3){ts.push(addTok(n,m.d2[i]));i+=n;}else{ts.push(data[i++]);}}
  if(data.length<1500000)ts=optimal(data,m,lo,hi,ts);
  for(const t of ts)all.push(t);
 }
 const refine=[];
 let offset=0,tokStart=0;
 // Refresh symbol costs from the first parse in locally stationary blocks.
 for(const tokEnd of boundaries(all)){
    let lo=offset,si=tokStart;
    for(let j=tokStart;j<tokEnd;j++){
      const t=all[j];offset+=t<256?1:t>>>16;
      if(j+1<tokEnd&&offset-lo<131072)continue;
      const part=optimal(data,m,lo,offset,all.slice(si,j+1));
      for(const v of part)refine.push(v);lo=offset;si=j+1;
    }
    tokStart=tokEnd;
 }
 const encode=ts=>{const out=new Bits();let at=0;for(const end of boundaries(ts)){emitBlock(out,ts,at,end,end===ts.length);at=end;}
 if(!ts.length)emitBlock(out,ts,0,0,true);return out.finish();};
 const r1=encode(all),r2=encode(refine),compressed=r1.length<r2.length?r1:r2;
 const check=Buffer.alloc(4);check.writeUInt32BE(adler(data));return Buffer.concat([Buffer.from([0x78,0xda]),compressed,check]);
}

export { Bits, frequencies, lengths as huffmanWidths, emitBlock };

export {codes,lc as lengthCode,dc as distanceCode,bl as lengthBase,bd as distanceBase,el as lengthExtra,ed as distanceExtra};
