(function(root){'use strict';
const aa={ALA:'A',ARG:'R',ASN:'N',ASP:'D',CYS:'C',GLN:'Q',GLU:'E',GLY:'G',HIS:'H',ILE:'I',LEU:'L',LYS:'K',MET:'M',PHE:'F',PRO:'P',SER:'S',THR:'T',TRP:'W',TYR:'Y',VAL:'V',SEC:'U'};
const radii={C:1.70,N:1.55,O:1.52,S:1.80,P:1.80,SE:1.90};
const key=(a)=>a.chain+':'+a.r+':'+a.ins;
function parse(text){
 const atoms=[], seen=new Set();let ended=false;
 for(const line of text.split(/\r?\n/)){
  if(line.startsWith('ENDMDL'))break;
  if(!line.startsWith('ATOM  ')||![' ','A'].includes(line[16]))continue;
  const name=line.slice(12,16).trim(),res=line.slice(17,20).trim(),chain=line[21]||' ',r=Number(line.slice(22,26)),ins=line[26]||' ',x=Number(line.slice(30,38)),y=Number(line.slice(38,46)),z=Number(line.slice(46,54)),q=Number(line.slice(60,66)),el=(line.slice(76,78).trim()||name[0]).toUpperCase();
  if(!radii[el]||!Number.isFinite(x)||!Number.isFinite(y)||!Number.isFinite(z)||!Number.isFinite(r)||!Number.isFinite(q))continue;
  const atom={name,res,aa:aa[res]||'X',chain,r,ins,x,y,z,q,el,rad:radii[el]+1.4};
  const id=key(atom)+':'+name;if(seen.has(id))continue;seen.add(id);atoms.push(atom);
 }
 return atoms;
}
function sphere(n){const a=[],g=Math.PI*(3-Math.sqrt(5));for(let i=0;i<n;i++){const y=1-2*(i+.5)/n,t=Math.sqrt(1-y*y),u=i*g;a.push([Math.cos(u)*t,y,Math.sin(u)*t])}return a}
function spatial(atoms,cell=8){let grid=new Map(),ix=x=>Math.floor(x/cell),at=(x,y,z)=>x+','+y+','+z;for(let i=0;i<atoms.length;i++){let p=atoms[i],k=at(ix(p.x),ix(p.y),ix(p.z));if(!grid.has(k))grid.set(k,[]);grid.get(k).push(i)}
 return (p,range=1)=>{let X=ix(p.x),Y=ix(p.y),Z=ix(p.z),out=[];for(let dx=-range;dx<=range;dx++)for(let dy=-range;dy<=range;dy++)for(let dz=-range;dz<=range;dz++)out.push(...(grid.get(at(X+dx,Y+dy,Z+dz))||[]));return out}}
const dist2=(a,b)=>(a.x-b.x)**2+(a.y-b.y)**2+(a.z-b.z)**2;
function area(atoms,i,neighbors,points){
 let a=atoms[i],near=neighbors(a).filter(j=>i!==j&&dist2(a,atoms[j])<(a.rad+atoms[j].rad)**2),exposed=0;
 for(const [dx,dy,dz] of points){let x=a.x+a.rad*dx,y=a.y+a.rad*dy,z=a.z+a.rad*dz,open=true;
  for(const j of near){let b=atoms[j];if((x-b.x)**2+(y-b.y)**2+(z-b.z)**2<b.rad*b.rad){open=false;break}}
  if(open)exposed++
 }
 return 4*Math.PI*a.rad*a.rad*exposed/points.length;
}
const ring=new Set(['CG','CD1','CD2','NE1','CE2','CE3','CZ2','CZ3','CH2']);
function reactive(a){return a.res==='CYS'?a.name==='SG':a.res==='MET'?a.name==='SD':a.res==='TRP'?ring.has(a.name):false}
function sequenceCheck(atoms,sequence){let cs=atoms.filter(a=>a.name==='CA');if(!sequence||cs.length!==sequence.length||new Set(cs.map(a=>a.chain)).size!==1)return false;return cs.every((a,i)=>a.r===i+1&&a.ins===' '&&a.aa===sequence[i])}
function analyze(atoms,n=96,progress=()=>{}){
 if(atoms.length>55000)throw Error('Model exceeds the interactive 55,000 heavy-atom limit.');
 const neighbors=spatial(atoms),pts=sphere(n),res=new Map();
 atoms.forEach((a,i)=>{if(!['CYS','MET','TRP'].includes(a.res))return;let k=key(a);if(!res.has(k))res.set(k,[]);res.get(k).push(i)});
 let result=[],done=0;
 for(let [k,ids] of res){
  let a=atoms[ids[0]],ca=ids.map(i=>atoms[i]).find(x=>x.name==='CA'),target=ids.filter(i=>reactive(atoms[i])),targetNeeded=a.res==='TRP'?9:1;
  if(!ca||target.length!==targetNeeded)continue;
  let total=0,atarget=0,max=0,contacts=new Map(),dss=null;
  for(let i of ids){let q=area(atoms,i,neighbors,pts);total+=q;if(reactive(atoms[i])){atarget+=q;max+=4*Math.PI*atoms[i].rad**2;
    for(let j of neighbors(atoms[i])){let b=atoms[j];if(key(b)===k)continue;let d=dist2(atoms[i],b);if(d<=16){let ky=key(b),prior=contacts.get(ky);if(!prior||d<prior.d*prior){contacts.set(ky,{r:b.r,chain:b.chain,aa:b.aa,atom:b.name,d:Math.sqrt(d)})}}
     if(a.res==='CYS'&&b.res==='CYS'&&b.name==='SG'&&d>=1.8**2&&d<=2.3**2&&(!dss||d<dss.d*dss.d))dss={r:b.r,chain:b.chain,d:Math.sqrt(d)}
    }
  }}
  result.push({r:a.r,chain:a.chain,aa:a.aa,q:ca.q,area:total,targetArea:atarget,targetFraction:atarget/max,contacts:[...contacts.values()].sort((a,b)=>a.d-b.d).slice(0,12),contactCount:contacts.size,disulfideCandidate:dss});
  if(++done%50===0)progress(done,res.size);
 }
 return {residues:result,atoms:atoms.length,points:n,probe:1.4,missingTarget:res.size-result.length};
}
const core={parse,sphere,spatial,area,analyze,sequenceCheck,reactive,dist2};root.StructChem=core;if(typeof module!=='undefined')module.exports=core;
})(typeof self!=='undefined'?self:globalThis);
