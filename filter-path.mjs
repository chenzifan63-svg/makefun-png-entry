import {deflateRawSync} from 'node:zlib';

// Once a stripe holds at least 32 KiB, its last 32 KiB completely determines
// the history available at the following stripe. Evaluate transitions between
// shortlisted filtered stripes, including their actual dictionary, and recover
// the lowest total cost across the image.
export function chooseFilterPath(baseline, sheets, stride, height) {
  const rows=Math.ceil(32768/stride), layers=[];
  const cost=(bytes,dict,level)=>deflateRawSync(bytes,{level,memLevel:8,dictionary:dict}).length;
  for(let y=0;y<height;y+=rows){
    const begin=y*stride,end=Math.min(height,y+rows)*stride;
    const incumbent=baseline.subarray(begin,end);
    const prior=baseline.subarray(Math.max(0,begin-32768),begin);
    const options=[incumbent];
    for(const sheet of sheets) {
      const region=sheet.subarray(begin,end);
      if(!options.some(b=>b.equals(region)))options.push(region);
    }
    const ranked=options.slice(1).map((b,index)=>({b,index,size:cost(b,prior,5)}));
    ranked.sort((a,b)=>a.size-b.size||a.index-b.index);
    // Keep a third competing history only when the measured rates are close.
    const limit=ranked.length>=3 && ranked[2].size<=ranked[0].size*1.025+4?3:2;
    const states=[incumbent,...ranked.slice(0,limit).map(e=>e.b)];
    const preceding=layers.at(-1);
    const scores=[],parents=[];
    for(const bytes of states){
      if(!preceding){scores.push(cost(bytes,prior,8));parents.push(0);continue;}
      let best=Infinity,winner=0;
      for(let i=0;i<preceding.states.length;i++){
        const previous=preceding.states[i];
        const dict=previous.subarray(Math.max(0,previous.length-32768));
        const bits=preceding.scores[i]+cost(bytes,dict,8);
        if(bits<best){best=bits;winner=i;}
      }
      scores.push(best);parents.push(winner);
    }
    layers.push({states,scores,parents});
  }
  const last=layers.at(-1).scores;
  let state=last.indexOf(Math.min(...last));
  const chunks=[];
  for(let i=layers.length-1;i>=0;i--){
    chunks.push(layers[i].states[state]);state=layers[i].parents[state];
  }
  return Buffer.concat(chunks.reverse(),baseline.length);
}

// Each input stream has already been encoded by the full encoder. Use its
// measured local rate for keeping a stripe. At a switch estimate only the
// change in available-history cost by replacing the actual 32KiB dictionary.
export function combinePaths(paths,rates,stride,height) {
  const span=Math.ceil(32768/stride)*stride,n=Math.ceil(paths[0].length/span);
  const parents=[],before=[0,0],pieces=[];
  for(let i=0;i<n;i++){
    const begin=i*span,end=Math.min(paths[0].length,begin+span);
    const next=[],parent=[];
    for(let s=0;s<2;s++){
      let flip=Infinity;
      if(i){
        const bytes=paths[s].subarray(begin,end);
        const own=paths[s].subarray(begin-32768,begin);
        const other=paths[1-s].subarray(begin-32768,begin);
        let penalty=0;
        if(!own.equals(other)){
          const size=(dict)=>deflateRawSync(bytes,{level:7,memLevel:8,dictionary:dict}).length;
          penalty=8*(size(other)-size(own))+16;
        }
        flip=before[1-s]+penalty;
      }
      parent[s]=flip<before[s]?1-s:s;
      next[s]=rates[s][i]+Math.min(before[s],flip);
    }
    parents.push(parent);before[0]=next[0];before[1]=next[1];
  }
  const sum=a=>a.reduce((x,y)=>x+y,0);
  let s=before[0]<=before[1]?0:1;
  const improvement=Math.min(sum(rates[0]),sum(rates[1]))-before[s];
  if(improvement<256)return null;
  for(let i=n-1;i>=0;i--){
    pieces.push(paths[s].subarray(i*span,Math.min(paths[s].length,(i+1)*span)));
    s=parents[i][s];
  }
  const mixed=Buffer.concat(pieces.reverse());
  return paths.some(p=>p.equals(mixed))?null:mixed;
}
