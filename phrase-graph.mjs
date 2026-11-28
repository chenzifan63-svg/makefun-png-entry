import {buildIndex} from './match-index.mjs';
import { deflateRawSync } from 'node:zlib';
import { Bits, frequencies, huffmanWidths, emitBlock } from './deflate.mjs';

const lengths=[3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,83,99,115,131,163,195,227,258];
const distances=[1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577];
const lengthExtra=lengths.map((_,i)=>i<8||i===28?0:Math.floor(i/4)-1);
const distanceExtra=distances.map((_,i)=>i<4?0:Math.floor(i/2)-1);
const llIndex=new Uint8Array(259), dIndex=new Uint8Array(32769);
for(let i=0;i<lengths.length;i++) llIndex.fill(i,lengths[i],lengths[i+1]??259);
for(let i=0;i<distances.length;i++) dIndex.fill(i,distances[i],distances[i+1]??32769);

class Reader {
  constructor(bytes) {this.bytes=bytes;this.position=0;}
  look(n) {
    const p=this.position>>>3, b=this.bytes;
    return ((b[p]|b[p+1]<<8|b[p+2]<<16)>>>(this.position&7)) & ((1<<n)-1);
  }
  read(n) {
    const result=this.look(n);this.position+=n;
    if(this.position>8*this.bytes.length) throw Error('Truncated DEFLATE stream');
    return result;
  }
}
class Writer {
  constructor(size) {this.bytes=Buffer.alloc(size+8);this.position=0;}
  put(v,n) {
    const p=this.position>>>3,x=v<<(this.position&7);
    this.bytes[p]|=x;this.bytes[p+1]|=x>>>8;this.bytes[p+2]|=x>>>16;
    this.position+=n;
    if(this.position>8*this.bytes.length)throw Error('Output exceeded its bound');
  }
  copy(reader,start,end) {
    reader.position=start;
    while(reader.position<end){const n=Math.min(15,end-reader.position);this.put(reader.read(n),n);}
  }
}

function alphabet(widths) {
  const max=Math.max(...widths), count=new Uint16Array(16), next=new Uint16Array(16);
  const reverse=new Uint16Array(widths.length), lookup=new Int16Array(1<<max).fill(-1);
  for(const n of widths) if(n) count[n]++;
  for(let n=1;n<=max;n++)next[n]=(next[n-1]+count[n-1])<<1;
  for(let sym=0;sym<widths.length;sym++) {
    const n=widths[sym]; if(!n)continue;
    let value=next[n]++, flipped=0;
    for(let k=0;k<n;k++){flipped=(flipped<<1)|(value&1);value>>>=1;}
    reverse[sym]=flipped;
    for(let j=flipped;j<lookup.length;j+=1<<n)lookup[j]=sym;
  }
  return {widths,reverse,lookup,max};
}
function symbol(reader,tree) {
  const sym=tree.lookup[reader.look(tree.max)];
  if(sym<0)throw Error('Unknown Huffman code');
  reader.read(tree.widths[sym]);return sym;
}
const fixedLiteral=alphabet(Array.from({length:288},(_,i)=>i<144?8:i<256?9:i<280?7:8));
const fixedDistance=alphabet(Array(32).fill(5));
const codeOrder=[16,17,18,0,8,7,9,6,10,5,11,4,12,3,13,2,14,1,15];
function trees(r,type) {
  if(type===1)return [fixedLiteral,fixedDistance];
  if(type!==2)throw Error('Invalid compressed block type');
  const nl=r.read(5)+257,nd=r.read(5)+1,nc=r.read(4)+4,c=Array(19).fill(0);
  for(let j=0;j<nc;j++)c[codeOrder[j]]=r.read(3);
  const code=alphabet(c), widths=[];
  while(widths.length<nl+nd){
    const s=symbol(r,code);
    if(s<16)widths.push(s);
    else {
      const n=s===16?r.read(2)+3:s===17?r.read(3)+3:r.read(7)+11;
      const width=s===16?widths.at(-1):0;
      if(width===undefined || widths.length+n>nl+nd)throw Error('Invalid code repeat');
      for(let j=0;j<n;j++)widths.push(width);
    }
  }
  return [alphabet(widths.slice(0,nl)),alphabet(widths.slice(nl))];
}

// Token vectors describe one legal parse of exactly the same filtered pixels.
// Each dictionary copy remains valid when clipped at either or both ends.
function parse(raw,keepBlocks,history=0) {
  const r=new Reader(raw), start=[], distance=[], blocks=[];
  let offset=0,final=0;
  do {
    const header=r.position,from=offset,begin=start.length;
    final=r.read(1);const type=r.read(2);
    if(type===0) {
      r.read((8-r.position%8)%8);
      const len=r.read(16),check=r.read(16);
      if((len^check)!==65535)throw Error('Invalid stored block');
      if(keepBlocks)return null; // Moving a stored header can change its byte alignment.
      for(let i=0;i<len;i++){start.push(offset++);distance.push(0);}
      r.position+=8*len;
    } else {
      const [lit,dist]=trees(r,type),body=r.position;
      while(true){
        const s=symbol(r,lit);
        if(s===256)break;
        start.push(offset);
        if(s<256){distance.push(0);offset++;}
        else{
          const k=s-257;
          if(k>=lengths.length)throw Error('Reserved length code');
          const n=lengths[k]+r.read(lengthExtra[k]),d=symbol(r,dist);
          if(d>=distances.length)throw Error('Reserved distance code');
          const delta=distances[d]+r.read(distanceExtra[d]);
          if(delta>offset+history)throw Error('Distance exceeds available history');
          distance.push(delta);offset+=n;
        }
      }
      if(keepBlocks)blocks.push({header,body,end:r.position,from,to:offset,begin,stop:start.length,
        lit:{widths:lit.widths,reverse:lit.reverse},dist:{widths:dist.widths,reverse:dist.reverse}});
    }
  } while(!final);
  start.push(offset);
  return {start:Int32Array.from(start),distance:Uint16Array.from(distance),blocks,size:offset};
}

function upper(a,value) {
  let lo=0,hi=a.length;
  while(lo<hi){const mid=(lo+hi)>>>1;if(a[mid]<=value)lo=mid+1;else hi=mid;}
  return lo;
}
function solve(block,parses,data,extra=null,allowEdges=true) {
  const {from,to,lit,dist}=block;
  const positions=new Set([from,to]);
  for(const p of parses) {
    for(let i=upper(p.start,from);i<p.start.length&&p.start[i]<to;i++)positions.add(p.start[i]);
  }
  if(extra){
    for(let k=upper(extra.knots,from-1);k<extra.knots.length&&extra.knots[k]<to;k++){
      const x=extra.knots[k];positions.add(x);
      for(let e=4*k;e<4*k+4&&extra.lens[e];e++)positions.add(Math.min(to,x+extra.lens[e]));
    }
  }
  const at=Int32Array.from([...positions].sort((a,b)=>a-b));
  const n=at.length, dp=new Float64Array(n), next=new Int32Array(n), take=new Uint16Array(n);
  const pointers=parses.map(p=>upper(p.start,to-1)-1);
  const price=new Float64Array(259);
  for(let l=3;l<=258;l++){const k=llIndex[l];price[l]=lit.widths[257+k]?lit.widths[257+k]+lengthExtra[k]:Infinity;}
  const picked=new Uint8Array(n);
  const seenDistance=new Int32Array(parses.length),seenLimit=new Int32Array(parses.length);
  let extraCursor=extra?upper(extra.knots,to-1)-1:-1;
  for(let i=n-2;i>=0;i--){
    const x=at[i],stop=at[i+1];
    let best=dp[i+1],target=i+1,copy=0;
    for(let j=x;j<stop;j++){const bits=lit.widths[data[j]];if(!bits){best=Infinity;break;}best+=bits;}
    for(let k=0;k<parses.length;k++){
      const p=parses[k];let h=pointers[k];
      while(p.start[h]>x)h--; pointers[k]=h;
      const d=p.distance[h],limit=Math.min(to,p.start[h+1]);
      seenDistance[k]=d;seenLimit[k]=limit;
      if(!d || limit-x<3)continue;
      let duplicate=false;
      for(let h=0;h<k;h++)if(seenDistance[h]===d&&seenLimit[h]>=limit){duplicate=true;break;}
      if(duplicate)continue;
      const ds=dIndex[d],width=dist.widths[ds];
      if(!width)continue;
      const distanceCost=width+distanceExtra[ds];
      for(let j=i+1;j<n && at[j]<=limit;j++) {
        const len=at[j]-x;if(len<3)continue;
        const cost=dp[j]+price[len]+distanceCost;
        if(cost<best){best=cost;target=j;copy=d;}
      }
    }
    if(extra && allowEdges){
      while(extraCursor>=0 && extra.knots[extraCursor]>x)extraCursor--;
      if(extraCursor>=0 && extra.knots[extraCursor]===x){
        for(let e=4*extraCursor;e<4*extraCursor+4&&extra.lens[e];e++){
          const d=extra.dists[e],ds=dIndex[d],width=dist.widths[ds];
          if(!width)continue;
          const costD=width+distanceExtra[ds],limit=Math.min(to,x+extra.lens[e]);
          for(let j=i+1;j<n && at[j]<=limit;j++){
            const len=at[j]-x;
            if(len<3)continue;
            const cost=dp[j]+price[len]+costD;
            if(cost<best){best=cost;target=j;copy=d;picked[i]=1;}
          }
        }
      }
    }
    dp[i]=best;next[i]=target;take[i]=copy;
  }
  if(!Number.isFinite(dp[0]))throw Error('Original parse was lost');
  let added=0;
  for(let i=0;i<n-1;i=next[i])added+=picked[i];
  return {at,next,take,added,bits:dp[0]+lit.widths[256]};
}
function emit(w,tree,s) {w.put(tree.reverse[s],tree.widths[s]);}
function encode(w,block,path,data) {
  const {at,next,take}=path;
  for(let i=0;i<at.length-1;i=next[i]){
    const x=at[i],stop=at[next[i]],d=take[i];
    if(d===0){for(let j=x;j<stop;j++)emit(w,block.lit,data[j]);}
    else{
      const len=stop-x,k=llIndex[len],s=dIndex[d];
      emit(w,block.lit,257+k);w.put(len-lengths[k],lengthExtra[k]);
      emit(w,block.dist,s);w.put(d-distances[s],distanceExtra[s]);
    }
  }
  emit(w,block.lit,256);
}

export function rewrite(data,zlibStream,sample=false,jointSearch=false,keepDonors=false,nine=null) {
  const raw=zlibStream.subarray(2,-4),original=parse(raw,true);
  if(!original)return {stream:zlibStream,skipped:'stored block',stats:[]};
  const others=[1,9].map(level=>parse(level===9 && nine ? nine.subarray(2,-4) : deflateRawSync(data,{level,memLevel:9}),false));
  const parses=[original,...others];
  if(parses.some(p=>p.size!==data.length))throw Error('Parse size mismatch');
  const writer=new Writer(raw.length),reader=new Reader(raw),stats=[];
  // Use compressed-bit quartiles to select four representative blocks per
  // image before making an end-to-end entry. Quantiles do not use image IDs.
  const blocks=original.blocks;
  const selected=new Set([1,3,5,7].map(k=>blocks.find(b=>b.end>=blocks.at(-1).end*k/8)));
  for(const block of blocks){
    if(!sample||selected.has(block)){
      const path=solve(block,parses,data);
      const base=block.end-block.body;
      // RFC 1951 permits length 258 to be spelled by code 284 as well as 285.
      // Keep original bytes whenever this or a tie makes the old body preferable.
      const saved=Math.max(0,base-path.bits);
      stats.push({original_bits:block.end-block.header,body_bits:base,saved_bits:saved});
      if(saved>0){
        writer.copy(reader,block.header,block.body);
        const before=writer.position;
        encode(writer,block,path,data);
        if(writer.position-before!==path.bits)throw Error('Body cost mismatch');
        continue;
      }
    }
    writer.copy(reader,block.header,block.end);
  }
  const result=Buffer.concat([zlibStream.subarray(0,2),writer.bytes.subarray(0,Math.ceil(writer.position/8)),zlibStream.subarray(-4)]);
  if(result.length>zlibStream.length)throw Error('Unexpected growth');
  const fixed=result.length<zlibStream.length?result:zlibStream;
  if(!jointSearch)return {stream:fixed,stats};
  let best=fixed;
  const rounds=jointSearch===true?2:jointSearch;
  for(let i=0;i<rounds;i++){
    const revised=optimizePartition(data,best,others);
    if(revised.length>=best.length)break;
    best=revised;
  }
  return {stream:best,stats,donors:keepDonors?parses:null};
}

function tokensOf(parse,data) {
  const tokens=new Uint32Array(parse.distance.length);
  for(let i=0;i<tokens.length;i++){
    const d=parse.distance[i],pos=parse.start[i];
    tokens[i]=d?((parse.start[i+1]-pos)<<16)|d:data[pos];
  }
  return tokens;
}
function pathTokens(path,data) {
  const tokens=[];
  for(let i=0;i<path.at.length-1;i=path.next[i]){
    const a=path.at[i],b=path.at[path.next[i]],d=path.take[i];
    if(d) tokens.push(((b-a)<<16)|d);
    else for(let j=a;j<b;j++)tokens.push(data[j]);
  }
  return tokens;
}
function bitsOf(tokens,first,last) {
  return emitBlock(null,tokens,first,last,false);
}

// Use local changes in the actual token alphabets to nominate both a shifted
// old boundary and one internal split. Only actual transmitted bits choose cuts.
function changePoints(tokens,blocks) {
  const ends=blocks.map(b=>b.stop), points=new Set([0,...ends]);
  const span=128, step=32;
  function symbolPair(t) {
    return t<256?[t]:[257+llIndex[t>>>16],286+dIndex[t&65535]];
  }
  const local=new Float64Array(Math.ceil(tokens.length/step));
  const entropy=Float64Array.from({length:span*2+1},(_,x)=>x?x*Math.log2(x):0);
  for(let x=span;x+span<=tokens.length;x+=step) {
    const left=new Uint16Array(316),right=new Uint16Array(316);
    let dl=0,dr=0;
    for(let j=x-span;j<x+span;j++){
      const t=tokens[j],h=j<x?left:right;
      for(const s of symbolPair(t))h[s]++;
      if(t>=256){if(j<x)dl++;else dr++;}
    }
    let gain=entropy[2*span]-2*entropy[span]+entropy[dl+dr]-entropy[dl]-entropy[dr];
    for(let s=0;s<316;s++) gain+=entropy[left[s]]+entropy[right[s]]-entropy[left[s]+right[s]];
    local[x/step]=gain;
  }
  function addPeak(low,high) {
    let best=-Infinity,where=-1;
    for(let x=Math.ceil(low/step)*step;x<=high;x+=step){
      const value=local[x/step];if(value>best){best=value;where=x;}
    }
    if(where>0&&where<tokens.length)points.add(where);
  }
  let begin=0;
  for(let i=0;i<ends.length;i++) {
    const end=ends[i],width=end-begin;
    if(width>=2*span)addPeak(begin+span,end-span);
    if(i+1<ends.length) {
      const radius=Math.min(480,Math.floor(width/3),Math.floor((ends[i+1]-end)/3));
      if(radius>=step)addPeak(end-radius,end+radius);
    }
    begin=end;
  }
  return [...points].sort((a,b)=>a-b);
}
function choosePartition(tokens,blocks) {
  const cuts=changePoints(tokens,blocks),dp=new Float64Array(cuts.length),next=new Int32Array(cuts.length);
  for(let i=cuts.length-2;i>=0;i--){
    dp[i]=Infinity;
    for(let j=i+1;j<cuts.length&&j<=i+7;j++) {
      if(j>i+1&&cuts[j]-cuts[i]>10000)break;
      const bits=bitsOf(tokens,cuts[i],cuts[j])+dp[j];
      if(bits<dp[i]){dp[i]=bits;next[i]=j;}
    }
  }
  const result=[];
  for(let i=0;i<cuts.length-1;i=next[i])result.push([cuts[i],cuts[next[i]]]);
  return result;
}
function optimizePartition(data,base,donors,extra=null) {
  const tape=parse(base.subarray(2,-4),true);
  if(!tape || tape.blocks.length===0 || tape.distance.length===0)return base;
  const tokens=tokensOf(tape,data),pieces=choosePartition(tokens,tape.blocks);
  const writer=new Bits();
  for(let i=0;i<pieces.length;i++) {
    const [first,last]=pieces[i], seed=tokens.subarray(first,last);
    const [lf,df]=frequencies(seed,0,seed.length);
    const model=f=>({widths:Array.from(huffmanWidths(f,15),n=>n||15)});
    const block={from:tape.start[first],to:tape.start[last],lit:model(lf),dist:model(df)};
    const path=solve(block,[tape,...donors],data,extra);
    const candidate=pathTokens(path,data);
    const best=bitsOf(candidate,0,candidate.length)<bitsOf(seed,0,seed.length)?candidate:seed;
    emitBlock(writer,best,0,best.length,i===pieces.length-1);
  }
  return Buffer.concat([base.subarray(0,2),writer.finish(),base.subarray(-4)]);
}

// Measure with the frozen second-round output. For a sampled screen, the
// index still sees earlier source bytes even when those bytes are outside
// the selected block. The three old parses are retained as explicit donors.
export function extendCoverage(data,base,joint,sample=false,previous=null) {
  const tape=parse(joint.subarray(2,-4),true),old=previous?.[0]??parse(base.subarray(2,-4),true);
  if(!tape || !old || !tape.size)return {stream:joint,stats:[]};
  const donors=previous??[old,...[1,9].map(level=>parse(deflateRawSync(data,{level,memLevel:9}),false))];
  const parses=[tape,...donors],blocks=tape.blocks;
  const selected=new Set([1,3,5,7].map(k=>blocks.find(b=>b.end>=blocks.at(-1).end*k/8)));
  const extra=buildIndex(data,parses,sample?[...selected].sort((a,b)=>a.from-b.from):null);
  const reader=new Reader(joint.subarray(2,-4)),writer=new Writer(joint.length),stats=[];
  for(const b of blocks){
    if(!sample || selected.has(b)){
      const path=solve(b,parses,data,extra);
      if(sample){
        const oldPath=solve(b,parses,data),knotsOnly=solve(b,parses,data,extra,false);
        stats.push({old:b.end-b.body,oldGraph:oldPath.bits,knotsOnly:knotsOnly.bits,newGraph:path.bits,added:path.added});
      }
      if(path.bits<b.end-b.body){
        writer.copy(reader,b.header,b.body);encode(writer,b,path,data);continue;
      }
    }
    writer.copy(reader,b.header,b.end);
  }
  const fixed=Buffer.concat([joint.subarray(0,2),writer.bytes.subarray(0,Math.ceil(writer.position/8)),joint.subarray(-4)]);
  let best=fixed.length<joint.length?fixed:joint;
  let runner=joint;
  if(!sample){
    const regrouped=optimizePartition(data,best,donors,extra);
    if(regrouped.length<best.length){runner=best;best=regrouped;}else runner=regrouped;
  }
  return {stream:best,runner,stats,proposals:extra.totalEdges};
}

// Account for the actual transmitted bits by uncompressed region. A phrase
// crossing a boundary is prorated by its covered bytes. The Huffman header
// and EOB are apportioned to that block in proportion to its token costs.
export function stripeBits(data,stream,span) {
  const tape=parse(stream.subarray(2,-4),true);
  if(!tape || tape.size!==data.length)return null;
  const total=new Float64Array(Math.ceil(data.length/span));
  for(const b of tape.blocks){
    const shares=new Map();
    let sum=0;
    for(let i=b.begin;i<b.stop;i++){
      const pos=tape.start[i],end=tape.start[i+1],d=tape.distance[i],len=end-pos;
      const k=llIndex[len],s=dIndex[d];
      const bits=d?b.lit.widths[257+k]+lengthExtra[k]+b.dist.widths[s]+distanceExtra[s]:b.lit.widths[data[pos]];
      sum+=bits;
      for(let x=pos;x<end;){
        const stripe=Math.floor(x/span),stop=Math.min(end,(stripe+1)*span);
        shares.set(stripe,(shares.get(stripe)??0)+bits*(stop-x)/len);x=stop;
      }
    }
    if(sum)for(const [stripe,value] of shares)total[stripe]+=value*(b.end-b.header)/sum;
  }
  return total;
}

export {parse as parseDeflate, tokensOf as parseTokens, bitsOf as tokenBits};
export {solve as solveOnTapes,pathTokens};
