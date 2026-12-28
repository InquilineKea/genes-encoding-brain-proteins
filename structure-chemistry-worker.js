importScripts('structure-chemistry-core.js');
self.onmessage=e=>{try{let atoms=StructChem.parse(e.data.pdb),matched=StructChem.sequenceCheck(atoms,e.data.sequence);let result=StructChem.analyze(atoms,e.data.samples,(done,total)=>postMessage({type:'progress',done,total}));postMessage({type:'done',matched,result})}catch(e){postMessage({type:'error',message:e.message})}};
