import {optimalDeflate} from './deflate.mjs';
import {rewrite,extendCoverage} from './phrase-graph.mjs';
import {refine} from './refine.mjs';

// The R6 encoder with shared donor parses and bounded adjacent repair windows.
export function finish(raw,native,stride,channels,nine=null) {
  const opt=native.length*2>raw.length?native:optimalDeflate(raw,stride,channels);
  const base=opt.length<native.length?opt:native;
  let stream=base,runner=native;
  if(base.length<=327680 && base.length*2<=raw.length){
    const joint=rewrite(raw,base,false,true,true,nine);
    const result=extendCoverage(raw,base,joint.stream,false,joint.donors);
    stream=result.stream;runner=result.runner??base;
  }
  return {stream:refine(raw,stream,'both',Math.min(800000,stream.length*16)).stream,runner};
}
