import {groupPath} from './row-groups.mjs';
import {mosaic} from './mosaic.mjs';
import {rebuild} from './reverse.mjs';
import {recode} from './codebook.mjs';
import {finish} from './finish.mjs';
import {repairPath,residualRows} from './lookahead.mjs';
import {chooseFilterPath,combinePaths} from './filter-path.mjs';
import { stripeBits } from './phrase-graph.mjs';
import { readFileSync, writeFileSync, mkdirSync, readdirSync } from 'node:fs';
import { join } from 'node:path';
import { crc32, constants, inflateSync, deflateSync, deflateRawSync } from 'node:zlib';

const SIG = Buffer.from([137,80,78,71,13,10,26,10]);
function getPixels(png: Buffer) {
  const w=png.readUInt32BE(16), h=png.readUInt32BE(20);
  if (png[24]!==8 || png[25]!==6 || png[28]!==0) throw Error('Expected noninterlaced RGBA8 input');
  const data: Buffer[]=[];
  for (let at=8;at+12<=png.length;) {
    const n=png.readUInt32BE(at);
    if (png.toString('ascii',at+4,at+8)==='IDAT') data.push(png.subarray(at+8,at+8+n));
    at+=12+n;
  }
  const raw=inflateSync(Buffer.concat(data));
  const stride=w*4;
  const rgba=Buffer.allocUnsafe(stride*h);
  for (let y=0;y<h;y++) {
    const at=y*(stride+1), start=y*stride, t=raw[at];
    if (t===0) {raw.copy(rgba,start,at+1,at+stride+1);continue;}
    for(let i=0;i<stride;i++){
      const a=i>=4?rgba[start+i-4]:0, b=y?rgba[start+i-stride]:0;
      const c=y&&i>=4?rgba[start+i-stride-4]:0;
      const p=t===1?a:t===2?b:t===3?(a+b)>>1:paeth(a,b,c);
      rgba[start+i]=raw[at+i+1]+p;
    }
  }
  return {w,h,rgba};
}
function paeth(a:number,b:number,c:number) {
  const ac=Math.abs(a-c),bc=Math.abs(b-c),d=Math.abs(a+b-2*c);
  return bc<=ac&&bc<=d?a:ac<=d?b:c;
}
function chunk(name:string,body:Buffer) {
  const out=Buffer.allocUnsafe(body.length+12);
  out.writeUInt32BE(body.length,0);out.write(name,4,4,'ascii');body.copy(out,8);
  out.writeUInt32BE(crc32(out.subarray(4,8+body.length)),8+body.length);
  return out;
}
type Form={type:number,ch:number,pixels:Buffer, palette?:Buffer, alpha?:Buffer};
function output(w:number,h:number,form:Form,data:Buffer) {
  const header=Buffer.alloc(13);header.writeUInt32BE(w,0);header.writeUInt32BE(h,4);
  header[8]=8;header[9]=form.type;
  return Buffer.concat([SIG,chunk('IHDR',header),...(form.palette?[chunk('PLTE',form.palette)]:[]),
    ...(form.alpha?[chunk('tRNS',form.alpha)]:[]),chunk('IDAT',data),chunk('IEND',Buffer.alloc(0))]);
}
function candidates(rgba:Buffer, w:number) {
  const words=new Uint32Array(rgba.buffer,rgba.byteOffset,rgba.length/4);
  let grey=true,opaque=true,hasKey=true,key=-1,cap=false;
  const table=new Map<number,number>();
  for(let i=0,j=0;i<words.length;i++,j+=4) {
    const rgb=words[i]&0xffffff, a=rgba[j+3];
    if(grey&&(rgba[j]!==rgba[j+1]||rgba[j]!==rgba[j+2]))grey=false;
    if(a!==255){
      opaque=false;
      if(a!==0)hasKey=false;
      if(key===-1)key=rgb;else if(key!==rgb)hasKey=false;
    }
    if(!cap){table.set(words[i],(table.get(words[i])??0)+1);if(table.size>256)cap=true;}
  }
  if(hasKey&&!opaque) for(let i=0;i<words.length;i++)
    if((words[i]>>>24)===255 && (words[i]&0xffffff)===key){hasKey=false;break;}
  const v:Form[]=[];
  const channels=(ch:number, type:number, alpha?:Buffer)=>{
    if(ch===4){v.push({ch,type,pixels:rgba,alpha});return;}
    const p=Buffer.allocUnsafe(words.length*ch);
    for(let i=0,j=0;i<rgba.length;i+=4,j+=ch){
      p[j]=rgba[i];if(ch===2)p[j+1]=rgba[i+3];else if(ch===3){p[j+1]=rgba[i+1];p[j+2]=rgba[i+2];}
    }
    v.push({ch,type,pixels:p,alpha});
  };
  if(grey && opaque) channels(1,0);
  else if(grey) channels(2,4);
  else if(opaque) {if(cap || table.size>80 || words.length<65536)channels(3,2);}
  else channels(4,6);
  if(hasKey&&!opaque) {
    const alpha=grey?Buffer.from([0,key&255]):Buffer.from([0,key&255,0,(key>>>8)&255,0,key>>>16]);
    grey?channels(1,0,alpha):channels(3,2,alpha);
  }
  if(!cap && !(grey && opaque && table.size>64)) {
    const bytes=(x:number)=>[x&255,(x>>>8)&255,(x>>>16)&255,x>>>24];
    const values=[...table.keys()], bytesList=values.map(bytes);
    const baseLookup=new Map(values.map((x,i)=>[x,i]));
    const idx=new Uint8Array(words.length);
    const edge=new Uint32Array(values.length**2), n=values.length;
    for(let i=0;i<idx.length;i++){
      const x=baseLookup.get(words[i])!;idx[i]=x;
      if(i%w!==0){const a=idx[i-1];if(a!==x){edge[a*n+x]++;edge[x*n+a]++;}}
      if(i>=w){const a=idx[i-w];if(a!==x){edge[a*n+x]++;edge[x*n+a]++;}}
    }
    const indices=values.map((_,i)=>i);
    const first=indices.slice(), frequency=indices.slice().sort((a,b)=>table.get(values[b])!-table.get(values[a])!);
    const near:number[]=[frequency[0]];
    const left=new Set(indices);left.delete(near[0]);
    while(left.size) {
      let best=-1, score=-1;
      for(const id of left) {
        const j=near[near.length-1], p=bytesList[j], q=bytesList[id];
        const closeness=1/(1+Math.abs(p[0]-q[0])+Math.abs(p[1]-q[1])+Math.abs(p[2]-q[2]));
        const merit=edge[j*n+id]+closeness;
        if(merit>score){score=merit;best=id;}
      }
      near.push(best);left.delete(best);
    }
    const seen=new Set<string>();
    for(const order of [first,near]) {
      order.sort((a,b)=>+(bytesList[a][3]===255)-+(bytesList[b][3]===255));
      const pattern=order.join(',');if(seen.has(pattern))continue;seen.add(pattern);
      const palette=Buffer.allocUnsafe(n*3), alpha=Buffer.alloc(n), px=Buffer.allocUnsafe(words.length), perm=new Uint8Array(n);
      let last=0;
      order.forEach((v,i)=>{
        perm[v]=i;
        const [r,g,b,a]=bytesList[v];
        palette.set([r,g,b],3*i);alpha[i]=a;if(a!==255)last=i+1;
      });
      for(let i=0;i<idx.length;i++)px[i]=perm[idx[i]];
      v.push({type:3,ch:1,pixels:px,palette,alpha:last?alpha.subarray(0,last):undefined});
    }
  }
  return v;
}
type Trial={raw:Buffer,form:Form, data:Buffer, size:number, index:number};
const Z=constants;
function overhead(f:Form){return 57+(f.palette?12+f.palette.length:0)+(f.alpha?12+f.alpha.length:0);}
// Trial one dictionary-aware scan-line predictor. Each row is evaluated against
// the actual filtered history chosen above it, not just an isolated byte histogram.
function rowLZ(form:Form,w:number,h:number) {
  const n=w*form.ch,ch=form.ch,s=n+1,out=Buffer.allocUnsafe(s*h),f=Array.from({length:5},()=>Buffer.allocUnsafe(s));
  let repeated=false;
  for(let y=0;y<h;y++){
    const src=y*n,p=form.pixels,at=y*s;
    const same=y>0&&p.subarray(src,src+n).equals(p.subarray(src-n,src));
    if(same&&repeated){out.copy(out,at,at-s,at);continue;}repeated=same;
    for(let t=0;t<5;t++)f[t][0]=t;
    for(let x=0;x<n;x++){const cur=p[src+x],left=x>=ch?p[src+x-ch]:0,up=y?p[src+x-n]:0,ul=y&&x>=ch?p[src+x-n-ch]:0;
      f[0][x+1]=cur;f[1][x+1]=cur-left;f[2][x+1]=cur-up;f[3][x+1]=cur-((left+up)>>1);f[4][x+1]=cur-paeth(left,up,ul);}
    const dict=out.subarray(Math.max(0,at-12288),at);let best=Infinity,win=0;
    for(let t=0;t<5;t++){const size=deflateRawSync(f[t],{dictionary:dict,level:4,memLevel:6,chunkSize:1024}).length;
      const cost=size*8+(y&&out[at-s]===t?0:2)+(t===0?0:1);
      if(cost<best){win=t;best=cost;}}
    f[win].copy(out,at);
  }
  return out;
}
// Prefer coherent scan-line strategies within image bands. Compare real compressed
// lengths with neighboring encoded bytes as a dictionary; include the five fixed
// and five mixed predictors, switching only when the local result warrants it.
function bandLZ(raw:Buffer[],s:number,h:number,rows:number){
 const out=Buffer.allocUnsafe(h*s);
 for(let y=0;y<h;y+=rows){const at=y*s,end=Math.min(h,y+rows)*s,dict=out.subarray(Math.max(0,at-32768),at);let win=0,best=Infinity;
   for(let k=0;k<raw.length;k++){const bytes=raw[k].subarray(at,end);let copy=false;
     for(let j=0;j<k;j++)if(raw[j].subarray(at,end).equals(bytes)){copy=true;break;}if(copy)continue;
     const sz=deflateRawSync(bytes,{level:5,memLevel:8,dictionary:dict,chunkSize:4096}).length;
     if(sz<best){win=k;best=sz;}
   }
   raw[win].copy(out,at,at,end);
 }
 return out;
}
function search(w:number,h:number,rgba:Buffer){
  let winner:Trial|undefined, serial=0;
  let bestFormRaw:Buffer[]=[];
  for (const form of candidates(rgba,w)) {
    const n=w*form.ch, cols=n+1, total=cols*h;
    const raw=Array.from({length:10},()=>Buffer.allocUnsafe(total));
    const counts=new Int32Array(256), pairSeen=new Int32Array(65536);
    const f=Array.from({length:5},()=>Buffer.allocUnsafe(n));
    const entropy=Float64Array.from({length:n+1},(_,i)=>i?i*Math.log2(i):0);
    let stamp=0,previousRowRepeated=false;
    for(let y=0;y<h;y++) {
      const src=y*n, at=y*cols, prior=src-n, pixels=form.pixels, ch=form.ch;
      const repeat=y>0&&pixels.subarray(src,src+n).equals(pixels.subarray(prior,src));
      if(repeat&&previousRowRepeated){for(const sheet of raw)sheet.copy(sheet,at,at-cols,at);continue;}previousRowRepeated=repeat;
      for(let i=0;i<n;i++) {
        const cur=pixels[src+i], a=i>=ch?pixels[src+i-ch]:0;
        const b=y?pixels[prior+i]:0, c=y&&i>=ch?pixels[prior+i-ch]:0;
        f[0][i]=cur;f[1][i]=cur-a;f[2][i]=cur-b;f[3][i]=cur-((a+b)>>1);f[4][i]=cur-paeth(a,b,c);
      }
      const scores=Array.from({length:5},()=>[0,0,0,0,0]);
      for(let t=0;t<5;t++) {
        stamp++;
        const d=f[t];counts.fill(0);
        let sum=0,pairs=0,trans=0,z2=0,prev=-1,dist=0;
        for(let i=0;i<n;i++){
          const x=d[i];counts[x]++;
          sum+=x<128?x:256-x;
          if(i>0){const k=(prev<<8)|x;if(pairSeen[k]!==stamp){pairSeen[k]=stamp;pairs++;}
            trans+=+(x!==prev);z2+=+(x===0&&prev===0);}
          prev=x;
        }
        for(let b=0;b<256;b++)dist+=entropy[counts[b]];
        scores[t]=[sum,pairs,-dist,trans,-z2];
        raw[t][at]=t;d.copy(raw[t],at+1);
      }
      const rawChoices=[0,0,0,0,0];
      for(let j=0;j<5;j++) {
        let best=Infinity;
        for(let t=0;t<5;t++){
          const x=j===3?scores[t][3]+2*scores[t][1]:j===4?scores[t][4]*1.0+1.5*scores[t][1]:scores[t][j];
          if(x<best){best=x;rawChoices[j]=t;}
        }
        const t=rawChoices[j];
        raw[5+j][at]=t;f[t].copy(raw[5+j],at+1);
      }
    }
    const trials:Trial[]=[],rank:{k:number,cost:number}[]=[];
    // Sample a spread of bands to avoid encoding ten complete candidates per
    // palette permutation. Finalists are always remeasured at full resolution.
    const span=Math.min(12,h),step=Math.max(1,Math.floor((h-span)/7));
    for(let k=0;k<raw.length;k++){
      let cost=0;
      for(let y=0;y+span<=h;y+=step){
        cost+=deflateRawSync(raw[k].subarray(y*cols,(y+span)*cols),{level:4,memLevel:7}).length;
        if(h===span)break;
      }
      rank.push({k,cost});
    }
    rank.sort((a,b)=>a.cost-b.cost||a.k-b.k);
    for(const {k} of rank.slice(0,3)) {
      const data=deflateSync(raw[k],{level:5,memLevel:9});
      trials.push({raw:raw[k],form,data,size:data.length+overhead(form),index:serial++});
    }
    trials.sort((x,y)=>x.size-y.size||x.index-y.index);
    if(!winner || trials[0].size<winner.size){winner=trials[0];bestFormRaw=raw;}
  }
  if(!winner)throw Error("No representation");
  let t=winner;
  if(t.form.type!==3)bestFormRaw.push(rowLZ(t.form,w,h));
  {
    const stripes=bandLZ(bestFormRaw,w*t.form.ch+1,h,12);
    const z=deflateSync(stripes,{level:5,memLevel:9});
    if(z.length<t.data.length)t={...t,raw:stripes,data:z};
  }
  // Little structure exists to exploit in an almost-incompressible stream.
  // Keep deterministic work bounded there instead of running a second compressor.
  const stride=w*t.form.ch+1;
  // For large native streams the bounded final stage often cannot refine a
  // proxy's choice. Keep the incumbent and skip the secondary path search.
  const explore=t.data.length<=327680 && (t.form.ch>=3 || t.form.type===0);
  const alternative=explore?chooseFilterPath(t.raw,bestFormRaw,stride,h):null;
  const paletteSheets=t.form.type===3?bestFormRaw.slice(0,5):null;
  bestFormRaw=[];
  let selected=t.raw,selectedNine:Buffer|null=null;
  if(alternative && !alternative.equals(t.raw)){
    // Price possible paths with native DEFLATE. Only the selected raw input
    // goes through match discovery, optimal parsing and block reconstruction.
    const span=Math.ceil(32768/stride)*stride;
    const compress=(raw:Buffer)=>deflateSync(raw,{level:9,memLevel:9});
    const original=compress(t.raw), challenger=compress(alternative);
    let cost=original.length;selectedNine=original;
    if(challenger.length<cost){selected=alternative;selectedNine=challenger;cost=challenger.length;}
    const left=stripeBits(t.raw,original,span),right=stripeBits(alternative,challenger,span);
    if(left && right){
      const mixed=combinePaths([t.raw,alternative],[left,right],stride,h);
      if(mixed){const z=compress(mixed);if(z.length<cost){selected=mixed;selectedNine=z;}}
    }
  }
  const native=selected===t.raw?t.data:deflateSync(selected,{level:5,memLevel:9});
  const initial=finish(selected,native,stride,t.form.ch,selectedNine);
  const incumbent=initial.stream;
  let best=recode(selected,incumbent),bestRaw=selected;
  let secondary=initial.runner;
  // Palette and four-channel residuals showed enough recoverable row-level
  // mismatch to warrant another candidate. Large streams use the R6 budget.
  if((t.form.type===3 || t.form.type===6) && incumbent.length<=327680 && selected.length<=4194304){
    const candidate=paletteSheets?groupPath(selected,paletteSheets,t.form.pixels,stride,h):
      repairPath(selected,residualRows(t.form.pixels,stride,t.form.ch),stride,h,incumbent);
    if(candidate){
      const estimate=(bytes:Buffer)=>deflateSync(bytes,{level:9,memLevel:9});
      const trialNine=estimate(candidate);
      const threshold=paletteSheets?Math.max(12,incumbent.length/2500):Math.max(64,incumbent.length/1000);
      if((selectedNine??estimate(selected)).length-trialNine.length>threshold){
        const result=finish(candidate,deflateSync(candidate,{level:5,memLevel:9}),stride,t.form.ch,trialNine);
        const encoded=recode(candidate,result.stream);
        const mix=mosaic(selected,best,candidate,encoded,stride);
        best=mix.stream;bestRaw=mix.raw;
        secondary=bestRaw===selected?initial.runner:bestRaw===candidate?result.runner:null;
      }
    }
  }
  if(secondary && !secondary.equals(best) && secondary.length<best.length*1.12){
    best=mosaic(bestRaw,best,bestRaw,secondary,stride).stream;
  }
  if(best.length>=98304){
    const result=rebuild(bestRaw,best,{budget:70000});
    if(result.stream.length<best.length)best=result.stream;
  }
  return output(w,h,t.form,best);
}
const I=process.env.MAKEFUN_INPUT_DIR??'/input';
const O=process.env.MAKEFUN_OUTPUT_DIR??'/output';
for(const dir of readdirSync(I).filter(x=>/^i[0-9]+$/.test(x)).sort()){
  const {w,h,rgba}=getPixels(readFileSync(join(I,dir,'image.png')));
  mkdirSync(join(O,dir),{recursive:true});
  writeFileSync(join(O,dir,'image.png'),search(w,h,rgba));
}
