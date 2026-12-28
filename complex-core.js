(function(root){'use strict';
const finite=x=>typeof x==='number'&&Number.isFinite(x);
function rank(entries,k){return entries.slice().sort((a,b)=>{let x=a[1][k],y=b[1][k];return (!finite(x)-!finite(y))||(finite(x)&&finite(y)?y-x:0)||a[0].localeCompare(b[0])})}
function filterComplex(rows,{query='',evidence='all',type='all',scope='all',selectedIds=[],atlasIds=[],partners={}}={}){
 let q=query.trim().toLowerCase(),sel=new Set(selectedIds),at=new Set(atlasIds);
 return rows.filter(r=>(evidence==='all'||evidence==='physical'&&r.physical||evidence==='other'&&!r.physical)&&(type==='all'||type===r.type)&&(scope==='all'||scope==='atlas'&&at.has(r.id)||scope==='gene'&&sel.has(r.id))&&(!q||[r.id,r.name,...r.proteins.flatMap(p=>[p.id,partners[p.base]?.symbol||''])].join(' ').toLowerCase().includes(q)))
}
function csv(entries){let keys=['complexCount','physicalCount','knownCopyCount','maxDistinct','maxKnownCopies','maxPhysicalDistinct','coMembers','physicalCoMembers','maxKnownMassKda','domainCount','sequenceLength','exactPdbCount','homologExampleCount','maxPdbProteinChains'],q=x=>'"'+String(x??'').replace(/"/g,'""')+'"';return [['gene','accession',...keys,'curated_complex_ids','representative_PDB_ids'],...entries.map(([g,z])=>[g,z.accession,...keys.map(k=>z[k]),z.ids.join(';'),z.structures.map(a=>a.id).join(';')])].map(r=>r.map(q).join(',')).join('\r\n')}
function parseCifTrace(text){
 // Selected archive coordinate exports use one row per atom; do not guess if the table is malformed.
 let lines=text.split(/\r?\n/),keys=[],inAtoms=false,points=[],idx={};
 for(let l of lines){
  if(l.startsWith('_atom_site.')){inAtoms=true;keys.push(l.trim().split(/\s+/)[0].slice(11));continue}
  if(!inAtoms)continue;
  if(!Object.keys(idx).length)keys.forEach((k,i)=>idx[k]=i);
  if(l.startsWith('#')&&points.length)break;
  if(!l.startsWith('ATOM')&&!l.startsWith('HETATM'))continue;
  let r=l.match(/"[^"]*"|'[^']*'|\S+/g);if(!r||r.length<keys.length)continue;
  const value=k=>r[idx[k]]?.replace(/^["']|["']$/g,'');
  if(!['CA','P'].includes(value('label_atom_id'))||value('group_PDB')!=='ATOM'||!['.','?','A',''].includes(value('label_alt_id')||''))continue;
  let v={chain:value('label_asym_id'),auth:value('auth_asym_id'),entity:value('label_entity_id'),r:Number(value('label_seq_id')),atom:value('label_atom_id'),name:value('label_comp_id'),x:Number(value('Cartn_x')),y:Number(value('Cartn_y')),z:Number(value('Cartn_z'))};
  if([v.r,v.x,v.y,v.z].every(Number.isFinite))points.push(v)
 }
 return points
}
root.ComplexCore={finite,rank,filterComplex,csv,parseCifTrace};if(typeof module!=='undefined')module.exports=root.ComplexCore
})(typeof window!=='undefined'?window:globalThis)
