import {Bits,frequencies,huffmanWidths,codes,lengthCode,distanceCode,lengthBase,distanceBase,lengthExtra,distanceExtra} from './deflate.mjs';
import {parseDeflate,parseTokens} from './phrase-graph.mjs';

const order=[16,17,18,0,8,7,9,6,10,5,11,4,12,3,13,2,14,1,15];
const extra=s=>s===16?2:s===17?3:s===18?7:0;

// With given costs for describing code lengths, solve the exact shortest
// description, including references to previous zero and cross-table runs.
function describe(widths,prices) {
  const n=widths.length,dp=new Int32Array(n+1),take=new Uint8Array(n),symbol=new Uint8Array(n);
  let run=0;
  for(let i=n-1;i>=0;i--){
    const value=widths[i];
    run=i+1<n && widths[i+1]===value?run+1:1;
    let best=dp[i+1]+prices[value],use=1,code=value;
    function consider(s,lo,hi){
      const price=prices[s]+extra(s);
      for(let k=lo;k<=Math.min(run,hi);k++){
        const v=dp[i+k]+price;
        if(v<best){best=v;use=k;code=s;}
      }
    }
    if(i>0 && widths[i-1]===value && run>=3)consider(16,3,6);
    if(value===0 && run>=3){consider(17,3,10);if(run>=11)consider(18,11,138);}
    dp[i]=best;take[i]=use;symbol[i]=code;
  }
  const freq=new Uint16Array(19),events=[];
  for(let i=0;i<n;i+=take[i]){const s=symbol[i];freq[s]++;events.push([s,take[i]]);}
  const lens=huffmanWidths(freq,7);let nc=19;
  while(nc>4 && !lens[order[nc-1]])nc--;
  const bits=17+nc*3+events.reduce((b,[s])=>b+lens[s]+extra(s),0);
  return {lens,events,nc,bits};
}
function bestHeader(lit,dist){
  let nl=lit.length,nd=dist.length;
  while(nl>257 && !lit[nl-1])nl--;
  while(nd>1 && !dist[nd-1])nd--;
  const sequence=[...lit.slice(0,nl),...dist.slice(0,nd)];
  let result=null;
  for(const start of [4,8]){
    let prices=new Uint8Array(19).fill(4);prices.fill(start,16);
    let last=Infinity;
    for(let it=0;it<4;it++){
      const item=describe(sequence,prices);
      if(!result||item.bits<result.bits)result=item;
      if(item.bits>=last)break;
      last=item.bits;prices=Uint8Array.from(item.lens,x=>x||8);
    }
  }
  return {...result,nl,nd};
}
// Smooth adjacent near-equal frequencies. Filling a short hole or tying
// neighbouring rare symbols can trade a few token bits for a shorter header.
function smooth(original,slack){
  const f=Float64Array.from(original);
  let end=f.length;
  while(end && !f[end-1])end--;
  for(let i=0;i<end;){
    let j=i+1,sum=f[i],hi=f[i],lo=f[i];
    while(j<end && j<i+12){
      const v=f[j],low=Math.min(lo,v),high=Math.max(hi,v);
      if(high-low>slack+low*0.2)break;
      hi=high;lo=low;sum+=v;j++;
    }
    if(j-i>=3 && sum)f.fill(Math.max(1,Math.round(sum/(j-i))),i,j);
    i=j;
  }
  return huffmanWidths(f,15);
}
function dot(counts,lens){let sum=0;for(let i=0;i<counts.length;i++)sum+=counts[i]*(lens[i]||0);return sum;}
function copy(out,packed,start,end){
  while(start<end){
    const j=start>>>3,n=Math.min(15,end-start);
    out.write(((packed[j]|packed[j+1]<<8|packed[j+2]<<16)>>>(start&7))&((1<<n)-1),n);
    start+=n;
  }
}
function emitHeader(out,h,last){
  const c=codes(h.lens);
  out.write(last?5:4,3);out.write(h.nl-257,5);out.write(h.nd-1,5);out.write(h.nc-4,4);
  for(let i=0;i<h.nc;i++)out.write(h.lens[order[i]],3);
  for(const [s,n] of h.events){
    out.write(c[s],h.lens[s]);if(s>=16)out.write(n-(s===18?11:3),extra(s));
  }
}
function emitTokens(out,tokens,l,d){
  const L=codes(l),D=codes(d);
  for(const t of tokens){
    if(t<256){out.write(L[t],l[t]);continue;}
    const n=t>>>16,dist=t&65535,k=lengthCode[n],j=distanceCode[dist];
    out.write(L[k+257],l[k+257]);out.write(n-lengthBase[k],lengthExtra[k]);
    out.write(D[j],d[j]);out.write(dist-distanceBase[j],distanceExtra[j]);
  }
  out.write(L[256],l[256]);
}
export function recode(raw,stream){
  if(stream.length>750000)return stream;
  const packed=stream.subarray(2,-4),tape=parseDeflate(packed,true);
  if(!tape)return stream;
  const tokens=parseTokens(tape,raw),out=new Bits();
  let total=0;
  for(let i=0;i<tape.blocks.length;i++){
    const b=tape.blocks[i],part=tokens.subarray(b.begin,b.stop);
    const [lf,df]=frequencies(part,0,part.length);
    const oldL=b.lit.widths,oldD=b.dist.widths;
    let extraBits=0;
    for(let k=0;k<lengthExtra.length;k++)extraBits+=lf[k+257]*lengthExtra[k];
    for(let k=0;k<distanceExtra.length;k++)extraBits+=df[k]*distanceExtra[k];
    let bits=b.end-b.header,chosen=null;
    const options=[[oldL,oldD],[huffmanWidths(lf,15),huffmanWidths(df,15)]];
    for(const tolerance of [1,4,10])options.push([smooth(lf,tolerance),smooth(df,tolerance)]);
    const seen=new Set();
    for(const [l,d] of options){
      // Fixed tables include reserved symbols, which may not appear in a
      // dynamic header. The frequency-derived candidates still work there.
      if(l.length>286||d.length>30)continue;
      const bodyBits=dot(lf,l)+dot(df,d)+extraBits;
      if(bodyBits+45>=bits)continue;
      const key=String(l)+'/'+String(d);
      if(seen.has(key))continue;seen.add(key);
      const head=bestHeader(l,d);
      if(bodyBits+head.bits<bits){bits=bodyBits+head.bits;chosen={l,d,head};}
    }
    if(chosen){emitHeader(out,chosen.head,i+1===tape.blocks.length);emitTokens(out,part,chosen.l,chosen.d);}
    else copy(out,packed,b.header,b.end);
    total+=bits;
  }
  const bytes=out.finish();
  if(bytes.length!==Math.ceil(total/8))throw Error('Codebook size mismatch');
  return bytes.length<packed.length?Buffer.concat([stream.subarray(0,2),bytes,stream.subarray(-4)]):stream;
}
export {copy as copyBits};
