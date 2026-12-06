'use strict';
// Specimen filters are applied to dataset membership first and to individual observations second.
function selectValues(id, values, desired, allLabel) {
  const valuesSorted = [...new Set(values.filter(Boolean))];
  const options = valuesSorted.map(value => new Option(value, value));
  if (allLabel) options.unshift(new Option(allLabel, ''));
  $(id).replaceChildren(...options);
  if (options.some(o => o.value === desired)) $(id).value = desired;
  $(id).disabled = options.length <= 1;
}
function specimenFields(cols) {
  const find = (...names) => names.find(key => cols.includes(key));
  return {type:find('sample_type','tissue','tissue_type'),stage:find('stage','developmental_stage','dev_stage'),
    library:find('sample_id','sample','library','library_id'),chrom:find('chromosome','chrom','chr','arm'),
    cx:find('chrom_x','chromosome_x','chrom1','chr1'),cy:find('chrom_y','chromosome_y','chrom2','chr2')};
}
function specimenMatch(row,fields) {
  return (!$('specimen').value || !fields.type || row[fields.type]===$('specimen').value)
    && (!$('development').value || !fields.stage || row[fields.stage]===$('development').value);
}
function seriesChoices(preferred,reset=false) {
  const choices=S.examples.filter(d=>d.assay===S.assay);
  if(S.imported?.assay===S.assay)choices.push(S.imported);
  const all=choices.flatMap(d=>d.samples||[]);let type=reset?'':$('specimen').value,stage=reset?'':$('development').value;
  selectValues('specimen',all.map(v=>v.sample_type),type,'All sample types');
  type=$('specimen').value;
  selectValues('development',all.filter(v=>!type||v.sample_type===type).map(v=>v.stage),stage,'All stages');
  stage=$('development').value;
  const fits=choices.filter(d=>!type&&!stage||(d.samples||[]).some(v=>(!type||v.sample_type===type)&&(!stage||v.stage===stage)));
  $('dataset').replaceChildren(...fits.map(d=>new Option(d.title,d.key)));
  if(fits.some(d=>d.key===preferred))$('dataset').value=preferred;
  return $('dataset').value;
}
function locusTable(d,run){
  const sample=d.samples.find(s=>s.sample_id===run);
  const [total,counts]=S.locusData[run];
  const rows=counts.map(([chrom,family,fragments])=>({family,chromosome:'chr'+chrom,
    CPM:1e6*fragments/total,estimated_fragments:fragments,input_fragments:total,
    sample_id:run,sample_type:sample.sample_type,stage:sample.stage,sex:sample.sex}));
  return dataTable(Object.keys(rows[0]),rows)
}
function locusChoices(d){
  return d.samples.filter(r=>specimenMatch(r,{type:'sample_type',stage:'stage'}))
}
function selectedLocus(){
  const d=S.current,run=$('library').value,s=d.samples.find(r=>r.sample_id===run);
  S.base=locusTable(d,run);S.fields=specimenFields(S.base.cols);
  $('specimen-summary').textContent=[d.species,s.sample_type,s.stage,s.sex,s.condition,run].filter(Boolean).join(' · ');
  $('source').href='https://www.ebi.ac.uk/ena/browser/view/'+run
}
function coordinateSelectors() {
  const d=S.current, cols=S.base?.cols||[], rows=S.base?.rows||[];
  S.fields=specimenFields(cols);
  const libraries=S.locusData ? locusChoices(d).map(s=>s.sample_id) : S.fields.library ? rows.filter(r=>specimenMatch(r,S.fields)).map(r=>r[S.fields.library]) : [];
  selectValues('library',libraries,$('library').value,S.locusData?undefined:'All libraries');
  if(S.locusData){for(const opt of $('library').options){const s=d.samples.find(v=>v.sample_id===opt.value);opt.text=[s.sample_id,s.sample_type,s.stage,s.sex,s.condition].filter(Boolean).join(' · ')}}
  $('library-label').hidden=!libraries.length;
  updateSampleSummary();
  if(S.locusData)selectedLocus();
  $('chrom-mode').value='filter'; $('mode-label').hidden=!d.pairFeature;
  $('chrom-note').textContent=''; updateChromosomes(true);
}
function updateSampleSummary(){
  const d=S.current;
  let samples=(d.samples||[]).filter(v=>(!$('specimen').value||v.sample_type===$('specimen').value)&&(!$('development').value||v.stage===$('development').value));
  const run=$('library').value, f=S.fields;
  if(run && f.library && !S.locusData){
    const r=S.base.rows.find(v=>v[f.library]===run && specimenMatch(v,f));
    if(r)samples=[{sample_type:r[f.type],stage:r[f.stage]}];
  }
  const types=[...new Set(samples.map(v=>v.sample_type).filter(Boolean))], stages=[...new Set(samples.map(v=>v.stage).filter(Boolean))];
  $('specimen-summary').textContent=[d.species,types.join(', ')||'Sample type unreported',stages.join(', '),d.condition].filter(Boolean).join(' · ');
}
function updateChromosomes(reset=false){
  const d=S.current, rows=S.base?.rows||[], f=S.fields, joined=$('chrom-mode').value==='compare'&&d.pairFeature;
  const contacts=!!(S.pack||d.fixedChrom||(f.cx&&f.cy));
  const single=d.chromCol||f.chrom, xWas=reset?'':$('xchrom').value, yWas=reset?'':$('ychrom').value;
  let xs=[],ys=[],all;
  if(S.pack){xs=Object.keys(S.pack.lengths);ys=xs}
  else if(d.fixedChrom){xs=[d.fixedChrom];ys=xs}
  else if(contacts){xs=rows.filter(r=>specimenMatch(r,f)).map(r=>r[f.cx])}
  else if(single){xs=rows.filter(r=>specimenMatch(r,f)).map(r=>r[single]);ys=xs;if(!joined&&d.assay!=='ChIP-seq'&&!d.key.startsWith('scatac-'))all='All chromosomes'}
  xs=[...new Set(xs.filter(Boolean))];
  $('xchrom-title').textContent=contacts||joined?'X-axis chromosome':'Chromosome';
  $('xchrom-label').hidden=!xs.length;$('ychrom-label').hidden=!(contacts||joined);
  selectValues('xchrom',xs,xWas||(joined&&xs.includes('X')?'X':all?'':xs[0]),all);
  if(contacts&&!S.pack&&!d.fixedChrom)ys=rows.filter(r=>specimenMatch(r,f)&&r[f.cx]===$('xchrom').value).map(r=>r[f.cy]);
  const x=$('xchrom').value;
  const available=[...new Set(ys.filter(Boolean))];
  selectValues('ychrom',available,yWas||(joined?available.find(c=>c!==x):(available.includes(x)?x:available[0])));
  let hint='';
  if(S.pack)hint=(S.pack.bin_bp/1000)+' kb bins · '+(x===$('ychrom').value?'within-chromosome contacts':'between-chromosome contacts');
  else if(d.fixedChrom)hint='High-resolution regional extract. Choose the whole-chromosome dataset for other pairs.';
  else if(joined)hint='Each point represents one shared '+d.pairFeature.replaceAll('_',' ')+'.';
  else if(!xs.length)hint=d.assay==='scRNA-seq'?'UMAP axes locate cells. This embedding has no chromosome-resolved measurements.':d.assay==='Bulk RNA-seq'?'This expression table aggregates TE families across the genome. Chromosome assignment requires locus-resolved counts.':'This table has no chromosome column.';
  else if(single&&d.assay==='scATAC-seq')hint='Deposited peak coordinates · sampled barcodes';
  $('chrom-note').textContent=hint;
}
function dataTable(cols,rows){
  const field=value=>String(value??'').replace(/[\r\n\t"]/g,c=>c==='"'?'""':c);
  const quote=value=>/[\r\n\t"]/.test(String(value??''))?'"'+field(value)+'"':String(value??'');
  return {cols,rows,txt:[cols,...rows.map(r=>cols.map(c=>r[c]))].map(r=>r.map(quote).join('\t')).join('\n')+'\n'};
}
function contactTable(pack,x,y){
  const xBins=Math.ceil(pack.lengths[x]/pack.bin_bp),yBins=Math.ceil(pack.lengths[y]/pack.bin_bp);
  const direct=pack.blocks[x+'|'+y],pixels=direct||pack.blocks[y+'|'+x];
  if(!pixels||pixels.length!==xBins*yBins)throw Error('Missing chromosome-pair data.');
  const centre=(i,chrom)=>(i*pack.bin_bp+Math.min((i+1)*pack.bin_bp,pack.lengths[chrom]))/2000;
  let rows=[];
  for(let j=0;j<yBins;j++)for(let i=0;i<xBins;i++){
    const v=pixels[direct?j*xBins+i:i*yBins+j];
    rows.push({chrom_x:x,chrom_y:y,bin_x_kb:centre(i,x),bin_y_kb:centre(j,y),contact:v??''});
  }
  return dataTable(['chrom_x','chrom_y','bin_x_kb','bin_y_kb','contact'],rows);
}
function chromosomePairs(d){
  const x=$('xchrom').value,y=$('ychrom').value, rows=S.base.rows.filter(r=>specimenMatch(r,S.fields));
  const left=new Map(),right=new Map();
  for(const r of rows){
    const c=r[d.chromCol],feature=r[d.pairFeature];
    if(c===x)left.set(feature,r[d.value]);if(c===y)right.set(feature,r[d.value]);
  }
  const sample=S.locusData ? d.samples.find(s=>s.sample_id===$('library').value) : null;
  const metadata=sample ? {sample_id:sample.sample_id,sample_type:sample.sample_type,stage:sample.stage,sex:sample.sex} : {};
  const pairs=[...left].filter(([key,val])=>number(val)!==null&&number(right.get(key))!==null).map(([key,val])=>({
    [d.pairFeature]:key,chrom_x:x,chrom_y:y,x_value:val,y_value:right.get(key),...metadata}));
  return dataTable([d.pairFeature,'chrom_x','chrom_y','x_value','y_value',...Object.keys(metadata)],pairs);
}
function currentCoordinates(d){
  return d.assay==='ChIP-seq'&&d.build?d.build+'|'+$('xchrom').value+'|midpoint_kb':d.coord;
}
function rowVisible(row) {
  const f=S.fields, d=S.current, c=$('xchrom').value;
  if(S.pairView)return true;
  if(!specimenMatch(row,f))return false;
  if($('library').value&&row[f.library]!==$('library').value)return false;
  if(S.pack||d.fixedChrom)return true;
  if(f.cx&&f.cy)return row[f.cx]===c&&row[f.cy]===$('ychrom').value;
  return !c||!f.chrom||row[f.chrom]===c;
}
function contextCaption(){
  const s=$('specimen-summary').textContent;
  return [s,S.locusData?'':$('library').value, $('xchrom-label').hidden?'':[$('xchrom').value,$('ychrom-label').hidden?'':$('ychrom').value].filter(Boolean).join(' × ')].filter(Boolean).join(' · ');
}
