'use strict';
const $=id=>document.getElementById(id);
const assays=['Hi-C','ATAC-seq','ChIP-seq','Bulk RNA-seq','scRNA-seq','scATAC-seq'];
const palettes={Viridis:[[0,'#440154'],[.25,'#3b528b'],[.5,'#21918c'],[.75,'#5ec962'],[1,'#fde725']],Cividis:[[0,'#00224e'],[.25,'#434e6c'],[.5,'#7d7c78'],[.75,'#bcae6c'],[1,'#fee838']],Magma:[[0,'#000004'],[.25,'#51127c'],[.5,'#b73779'],[.75,'#fc8961'],[1,'#fcfdbf']],Blues:[[0,'#f7fbff'],[.5,'#6baed6'],[1,'#08306b']],RdBu:[[0,'#2166ac'],[.5,'#f7f7f7'],[1,'#b2182b']]};
const unitsByColumn={percent_of_chromosome:'Chromosome covered (%)',percent_of_TE_bases:'Share of TE bases (%)',class_bp:'Class-covered bp',span_bp:'Chromosome span (bp)'};
const inks=['#216c68','#688839','#75639d','#b15e44','#396c97','#ab7752'];
const S={examples:[],catalogue:[],rows:[],cols:[],overlay:null,current:null,seq:0};
const control=(id,label,options)=>'<label>'+label+'<select id="'+id+'">'+options.map(x=>'<option>'+x+'</option>').join('')+'</select></label>';
const inp=(id,label,value,type='text',extra='')=>'<label>'+label+'<input id="'+id+'" type="'+type+'" value="'+value+'" '+extra+'></label>';
const choice=(id,label)=>control(id,label,[]);
$('control-body').innerHTML=control('kind','Plot',['heatmap','scatter','line','bar','dot'])+
choice('x','X axis')+choice('y','Y axis')+choice('value','Colour / matrix value')+
'<details><summary>Filter observations</summary>'+choice('filtercol','Filter column')+choice('filterval','Retain value')+'</details><details><summary>Encoding &amp; statistics</summary>'+choice('group','Series / cluster')+choice('size','Dot area (e.g. TE copies)')+choice('pcol','Raw P value')+
control('adjust','Adjustment family: table',['Benjamini–Hochberg','Benjamini–Yekutieli','Holm','Bonferroni','Unadjusted'])+
control('norm','Measurement transform',['Original','log1p','log2(1+x)','Z-score across table','CPM from library size'])+choice('denom','Whole-library denominator')+'</details>'+
'<details open><summary>Appearance</summary>'+control('palette','Colour map',['Viridis','Cividis','Magma','Blues','RdBu'])+
inp('title','Figure title','')+control('font','Typeface',['Arial','Georgia','Times New Roman','Courier New'])+
'<div class="pair">'+inp('fontsize','Text (px)',13,'number','min="8" max="40"')+inp('dotsize','Marker (px)',9,'number','min="2" max="80"')+'</div>'+
control('shape','Marker shape',['circle','square','diamond','triangle-up','cross'])+
'<div class="pair">'+inp('width','Export width',1050,'number','min="320" max="3600"')+inp('height','Height (px)',520,'number','min="260" max="2400"')+'</div>'+
control('scale','PNG resolution',['1×','2×','3×','4×'])+'</details>';
let timer;
function message(s){$('status').textContent=s;clearTimeout(timer);if(s)timer=setTimeout(()=>{$('status').textContent=''},12000)}
function el(tag,txt){let e=document.createElement(tag);if(txt!==undefined)e.textContent=txt;return e}
function option(id,values,selected){let e=$(id);e.replaceChildren(...values.map(v=>new Option(v||'—',v)));if(values.includes(selected))e.value=selected}
function link(text,url){let a=el('a',text);if(/^https:\/\//.test(url)){a.href=url;a.target='_blank';a.rel='noopener'}return a}
function note(err){message(err.message||String(err))}
async function get(path){let r=await fetch('atlas/data/'+path+'?v=chrom-2');if(!r.ok)throw Error('Could not load '+path);return r}
function parse(txt){
 const s=txt.replace(/^\uFEFF/,'').replace(/[\r\n]+$/,''),sep=s.split(/\r?\n/,1)[0].includes('\t')?'\t':',';let arr=[],line=[],v='',q=false;
 for(let i=0;i<s.length;i++){let c=s[i];if(c==='"'){if(q&&s[i+1]==='"'){v+='"';i++}else q=!q}
 else if(c===sep&&!q){line.push(v);v=''}else if(c==='\n'&&!q){line.push(v.replace(/\r$/,''));arr.push(line);line=[];v=''}else v+=c}
 if(q)throw Error('Unclosed quote in table');line.push(v.replace(/\r$/,''));arr.push(line);
 let cols=arr.shift();if(cols.length<2||new Set(cols).size!==cols.length||cols.some(c=>!c))throw Error('Use two or more unique, nonempty column headings.');
 let rows=arr.filter(r=>r.some(Boolean)).map((r,i)=>{if(r.length!==cols.length)throw Error('Unexpected field count on row '+(i+2));return Object.fromEntries(cols.map((c,j)=>[c,r[j]]))});
 if(!rows.length)throw Error('The table has no data rows.');return {cols,rows,txt}
}
function number(s){if(s===undefined||s===null||String(s).trim()==='')return null;let n=Number(s);return Number.isFinite(n)?n:null}
function adjustP(values,method){
 let a=values.map((p,i)=>[p,i]).filter(([p])=>p!==null).sort((a,b)=>a[0]-b[0]);let m=a.length,out=values.map(()=>null);
 if(a.some(([p])=>p<0||p>1))throw Error('Raw P values must lie between 0 and 1.');
 if(method==='Holm'){let last=0;a.forEach(([p,i],j)=>{out[i]=last=Math.min(1,Math.max(last,(m-j)*p))})}
 else{let last=1,harmonic=method==='Benjamini–Yekutieli'?a.reduce((s,_,j)=>s+1/(j+1),0):1;
 for(let j=m-1;j>=0;j--){let [p,i]=a[j];out[i]=method==='Unadjusted'?p:method==='Bonferroni'?Math.min(1,p*m):(last=Math.min(last,p*m*harmonic/(j+1),1))}}
 return out
}
function opts(){return Object.fromEntries(['kind','x','y','value','group','size','pcol','adjust','norm','denom','palette','title','font','fontsize','dotsize','shape','width','height','scale','filtercol','filterval','specimen','development','library','chrom-mode','xchrom','ychrom'].map(k=>[k,$(k).value]))}
function setControls(data, config) {
 S.rows=data.rows;S.cols=data.cols;S.txt=data.txt;
 option('filtercol',['',...data.cols],'');option('filterval',[''],'');
 option('x',data.cols,config.x);option('y',data.cols,config.y);
 for(let key of ['value','group','size','pcol','denom'])option(key,['',...data.cols],config[key]||'');
 $('kind').value=config.kind;
}
function setView(reset=false) {
 const d=S.current;
 const paired=!!(d.pairFeature&&$('chrom-mode').value==='compare'),changed=S.pairView!==paired;
 S.pairView=paired;
 const data=S.pack?contactTable(S.pack,$('xchrom').value,$('ychrom').value):paired?chromosomePairs(d):S.base;
 if(reset||changed)setControls(data,paired?{x:'x_value',y:'y_value',kind:'scatter'}:d);
 else {S.rows=data.rows;S.cols=data.cols;S.txt=data.txt}
 for(const id of ['kind','x','y','value'])$(id).disabled=paired;
 return plot()
}
function install(data,d,pack=null,loci=null) {
 S.base=data;S.pack=pack;S.locusData=loci;S.current=d;S.overlay=[];$('overlay').value='';
 coordinateSelectors();$('norm').value=d.assay==='Hi-C'?'log1p':'Original';$('title').value=d.title;$('assay-tag').textContent=d.assay+' / '+d.species;
 $('provenance').textContent=d.detail;$('source').hidden=!d.source;
 if(d.source){if(!S.locusData)$('source').href=d.source;$('source').textContent=d.assay==='TE annotation'?'Source table & methods ↗':'Archive record ↗'}
 return setView(true)
}
function axis(r,key){return r[key]}
function transform(rows,col,s){
 let v=rows.map(r=>number(r[col]));if((s.norm.includes('log')||s.norm.startsWith('CPM'))&&v.some(x=>x!==null&&x<0))throw Error('This transform requires nonnegative measurements.');
 if(s.norm.startsWith('CPM')){if(!s.denom)throw Error('Select the whole-library denominator for CPM.');return v.map((x,i)=>{let den=number(rows[i][s.denom]);if(x===null)return null;if(den===null||den<=0)throw Error('Each measured row needs a positive library size.');return x/den*1e6})}
 if(s.norm==='log1p')return v.map(x=>x===null?null:Math.log1p(x));if(s.norm==='log2(1+x)')return v.map(x=>x===null?null:Math.log2(1+x));
 if(s.norm.startsWith('Z-score')){let a=v.filter(x=>x!==null),avg=a.reduce((s,x)=>s+x,0)/a.length,sd=Math.sqrt(a.reduce((s,x)=>s+(x-avg)**2,0)/a.length);if(!sd)throw Error('Z-scores require variation across measured values.');return v.map(x=>x===null?null:(x-avg)/sd)}
 return v
}
function numctl(id,lo,hi){let n=Number($(id).value);if(!Number.isFinite(n)||n<lo||n>hi)throw Error(id+' must be between '+lo+' and '+hi);return n}
function clean(s){return String(s??'').replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;')}
function axisValues(rows,key){let a=rows.map(r=>r[key]);return a.every(v=>number(v)!==null)?a.map(Number):a.map(clean)}
function stars(p){return p===null?'':p<.001?'***':p<.01?'**':p<.05?'*':''}
async function plot(){
 if(!S.current)return;S.valid=false;if(!window.Plotly)throw Error('The plotting library could not load. Check the network and reload.');
 let s=opts(),rows=S.rows,h=numctl('height',260,2400),fs=numctl('fontsize',8,40),dot=numctl('dotsize',2,80),traces=[],annotations=[];
 let x=axisValues(rows,s.x),y=axisValues(rows,s.y),field=['heatmap','dot'].includes(s.kind)||s.kind==='scatter'&&s.value?s.value:s.y;
 if(['line','bar'].includes(s.kind)&&s.value&&s.value!==s.y)field=s.y;
 if(!field&&s.kind!=='scatter')throw Error('Select a numeric measurement.');
 let z=transform(rows,field||s.y,s),q=s.pcol?adjustP(rows.map(r=>{let v=number(r[s.pcol]);if(r[s.pcol]&&v===null)throw Error('Raw P values must be numeric or blank.');return v}),s.adjust):rows.map(()=>null);
 if(S.pairView&&s.norm!=='Original')x=transform(rows,s.x,s);
 let keep=rows.map((r,i)=>i).filter(i=>rowVisible(rows[i])&&(!s.filtercol||!s.filterval||rows[i][s.filtercol]===s.filterval));
 rows=keep.map(i=>rows[i]);x=keep.map(i=>x[i]);y=keep.map(i=>y[i]);z=keep.map(i=>z[i]);q=keep.map(i=>q[i]);
 const baseUnit=unitsByColumn[field]||(S.current.key==='imported'||field!==(S.current.value||S.current.y)?field:S.current.unit||field);const units=s.norm==='Original'?baseUnit:s.norm+' · '+baseUnit;
 const colorbar={title:{text:clean(units),side:'right'},thickness:13,len:.83};
 if(!rows.length){await Plotly.purge('plot');$('plot').textContent='No observations match the selected sample, stage and chromosome.';return}
 if(!z.some(n=>n!==null)&&s.kind!=='scatter'&&!S.pack)throw Error('Select a numeric measurement.');
 const groups=s.group?[...new Set(rows.map(r=>r[s.group]))]:[''];
 const colorFrom=s.value&&(!s.group||s.kind==='dot');
 const plotY=['line','bar'].includes(s.kind)||s.kind==='scatter'&&!s.value&&s.norm!=='Original'?z:y;
 if(s.kind==='heatmap'){
  if(!s.value)throw Error('Select a quantitative matrix value.');
  let xs=[...new Set(x)],ys=[...new Set(y)];if(xs.every(v=>typeof v==='number'))xs.sort((a,b)=>a-b);if(ys.every(v=>typeof v==='number'))ys.sort((a,b)=>a-b);
  if(xs.length*ys.length>1500000)throw Error('This matrix is too large for a browser preview. Select a smaller region in Processing.');
  let mat=ys.map(()=>xs.map(()=>null)),ix=new Map(xs.map((v,i)=>[v,i])),iy=new Map(ys.map((v,i)=>[v,i])),seen=new Set();
  rows.forEach((r,i)=>{let j=iy.get(y[i]),k=ix.get(x[i]),key=j+','+k;if(seen.has(key))throw Error('Heatmap coordinates repeat. Aggregate replicates explicitly or choose different axes.');seen.add(key);mat[j][k]=z[i]});
  traces.push({type:'heatmap',x:xs,y:ys,z:mat,colorscale:palettes[s.palette],colorbar,hoverongaps:false,hovertemplate:'%{x} · %{y}<br>%{z:.4g}<extra></extra>'})
 }else{
  let sizes=s.size?rows.map(r=>number(r[s.size])):null;if(sizes&&sizes.some(v=>v===null||v<0))throw Error('Dot area requires a nonnegative measurement on each row.');
  let maxsize=sizes?sizes.reduce((a,b)=>Math.max(a,b),0):0;
  groups.forEach((g,gi)=>{let ids=rows.map((r,i)=>i).filter(i=>!s.group||rows[i][s.group]===g);
   let marker={symbol:s.shape,size:sizes?ids.map(i=>sizes[i]):dot,color:inks[gi%inks.length],opacity:.87};
   if(sizes){marker.sizemode='area';marker.sizeref=2*(maxsize||1)/(dot*dot)}
   if(colorFrom&&['scatter','dot'].includes(s.kind)){marker.color=ids.map(i=>z[i]);marker.coloraxis='coloraxis'}
   traces.push({type:s.kind==='bar'?'bar':'scatter',mode:s.kind==='line'?'lines':'markers',x:ids.map(i=>x[i]),y:ids.map(i=>plotY[i]),name:clean(g||S.current.unit||s.y),marker,line:{color:inks[gi%inks.length],width:1.8},showlegend:!!s.group,connectgaps:false})
  })
 }
 if(s.pcol)annotations.push({xref:'paper',yref:'paper',x:0,y:1.04,xanchor:'left',text:clean(s.adjust)+' · * <0.05, ** <0.01, *** <0.001',showarrow:false,font:{size:10}});
 if(s.pcol)rows.forEach((r,i)=>{if(stars(q[i])&&plotY[i]!==null)annotations.push({x:x[i],y:plotY[i],text:stars(q[i]),showarrow:false,yshift:s.kind==='heatmap'?0:9,font:{color:'#1e2330',size:fs},bgcolor:'rgba(255,255,255,.72)'})});
 let axisBase={automargin:true,gridcolor:'#e4ebe7',zeroline:false,linecolor:'#91a49d',showline:true,ticks:'outside',ticklen:3};
 let layout={autosize:true,height:h,title:{text:clean(s.title),x:.06,xanchor:'left',font:{size:fs+4}},font:{family:s.font,size:fs,color:'#203936'},margin:{l:65,r:35,b:75,t:59},paper_bgcolor:'#fff',plot_bgcolor:'#fff',xaxis:{...axisBase,title:{text:clean(s.x)}},yaxis:{...axisBase,title:{text:clean(['line','bar'].includes(s.kind)?units:s.y)}},annotations,legend:{orientation:'h',y:1.02,x:0},coloraxis:{colorscale:palettes[s.palette],colorbar},hovermode:'closest'};
 const cx=$('xchrom').value,cy=$('ychrom').value;
 if((S.pack||S.current.fixedChrom||(S.fields.cx&&S.fields.cy))&&s.kind==='heatmap'){
   if(s.x==='bin_x_kb')layout.xaxis.title.text=clean(cx)+' position (kb)';
   if(s.y==='bin_y_kb')layout.yaxis.title.text=clean(cy)+' position (kb)';
   layout.yaxis.scaleanchor='x';layout.xaxis.constrain='domain';layout.yaxis.constrain='domain';
 }
 if(S.pairView){
   layout.xaxis.title.text=clean(cx)+' · '+clean(S.current.unit)+(s.norm==='Original'?'':' · '+clean(s.norm));
   layout.yaxis.title.text=clean(cy)+' · '+clean(S.current.unit)+(s.norm==='Original'?'':' · '+clean(s.norm));
   if(s.x==='x_value'&&s.y==='y_value'&&traces[0]){traces[0].text=rows.map(r=>clean(r[S.current.pairFeature]));traces[0].hovertemplate='%{text}<br>X: %{x:.4g}<br>Y: %{y:.4g}<extra></extra>'}
 }
 layout.annotations.push({xref:'paper',yref:'paper',x:0,y:1.025,xanchor:'left',yanchor:'bottom',text:clean(contextCaption()),showarrow:false,font:{size:10,color:'#526461'}});
 if(s.pcol)layout.annotations[0].y=1.09;
 layout.margin.t=85;
 if(s.kind==='scatter'&&s.x==='UMAP1'&&s.y==='UMAP2')layout.yaxis.scaleanchor='x';
 if(S.overlay?.length){if(s.kind!=='line'||s.norm!=='Original')throw Error('Aligned overlays use a line plot in original units.');let total=S.overlay.length+1, band=1/total;
 layout.yaxis.domain=[1-band+.04,1];
 S.overlay.forEach((o,j)=>{if(o.x!==s.x)throw Error('Clear overlays before changing the coordinate axis.');let n=j+2;layout['yaxis'+n]={...axisBase,domain:[Math.max(0,1-n*band+.035),1-(n-1)*band-.035],title:{text:clean(o.unit)}};traces.push({type:'scatter',mode:'lines',x:o.rows.map(r=>Number(r[s.x])),y:o.rows.map(r=>number(r[o.field])),yaxis:'y'+n,name:clean(o.name),line:{color:inks[n]}})})}
 S.valid=false;await Plotly.react('plot',traces,layout,{responsive:true,displaylogo:false,modeBarButtonsToRemove:['toImage','sendDataToCloud']});S.q=q;S.z=z;S.shown=rows;S.valid=true
}
function refresh(){S.valid=false;plot().catch(note)}
async function selectExample(key) {
 const d=key==='imported'?S.imported:S.examples.find(e=>e.key===key);if(!d)return;
 S.valid=false;const n=++S.seq;
 try{
  const pack=d.contactFile?await (await get(d.contactFile)).json():null;
  const loci=d.locusFile?await (await get(d.locusFile)).json():null;
  const data=pack||loci?null:d.key==='imported'?S.importTable:parse(await (await get(key+'.tsv')).text());
  if(n===S.seq)await install(data,d,pack,loci)
 }catch(e){if(n===S.seq){S.valid=false;Plotly.purge('plot');$('plot').textContent='Unable to display this dataset.';throw e}}
}
async function assay(name,preferred){
 S.assay=name;document.querySelectorAll('#assays button').forEach(b=>b.classList.toggle('active',b.textContent===name));
 await selectExample(seriesChoices(preferred,true))
}
for(const id of ['specimen','development'])$(id).onchange=()=>{
 if(id==='specimen')$('development').value='';
 const key=seriesChoices($('dataset').value);
 selectExample(key).catch(note)
};
for(const id of ['xchrom','ychrom','chrom-mode'])$(id).onchange=()=>{
 updateChromosomes(false);
 S.overlay=[];setView().catch(note)
};
$('library').onchange=()=>{if(S.locusData){selectedLocus();updateChromosomes(false);setView().catch(note)}else {updateSampleSummary();refresh()}};
function download(blob,name){let u=URL.createObjectURL(blob),a=el('a');a.href=u;a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(u),60000)}
function filename(){return [S.current.key,$('library').value,$('xchrom').value,$('ychrom-label').hidden?'':$('ychrom').value,$('kind').value].filter(Boolean).join('-').replace(/[^a-z0-9._-]+/ig,'_')}
$('export').onclick=async()=>{try{if(!S.valid)throw Error('Resolve the figure settings before exporting.');const width=numctl('width',320,3600),height=numctl('height',260,2400),f=$('format').value,name=filename(),opt={width,height};
 if(f==='PDF'){let url=await Plotly.toImage('plot',{format:'svg',...opt});let text=await (await fetch(url)).text();let svg=new DOMParser().parseFromString(text,'image/svg+xml').documentElement;
 let pdf=new window.jspdf.jsPDF({orientation:width>=height?'landscape':'portrait',unit:'pt',format:[width*.75,height*.75]});await pdf.svg(svg,{x:0,y:0,width:width*.75,height:height*.75});pdf.save(name+'.pdf')}
 else await Plotly.downloadImage('plot',{format:f.toLowerCase(),filename:name,...opt,scale:f==='PNG'?parseInt($('scale').value):1})
 }catch(e){note(e)}};
$('getdata').onclick=()=>download(new Blob([S.txt],{type:'text/plain;charset=utf-8'}),filename()+(S.txt.split('\n')[0].includes('\t')?'.tsv':'.csv'));
$('getvalues').onclick=()=>{if(!S.valid)return message('Resolve the settings before exporting.');const csvField=v=>'"'+String(v??'').replaceAll('"','""')+'"';let tab=[S.cols.concat(['plot_measurement','adjusted_p','stars']),...S.shown.map((r,i)=>S.cols.map(c=>r[c]).concat([S.z[i],S.q[i],stars(S.q[i])]))];download(new Blob([tab.map(r=>r.map(csvField).join(',')).join('\n')],{type:'text/csv'}),filename()+'-values.csv')};
$('getsettings').onclick=()=>download(new Blob([JSON.stringify({dataset:S.current,displayedSpecimen:contextCaption(),parameters:opts(),overlay:(S.overlay||[]).map(({name,unit,x,field})=>({name,unit,x,field})),multipleTestingFamily:'all nonmissing raw P values in loaded table',exportFormat:$('format').value},null,2)],{type:'application/json'}),filename()+'.json');
$('control-body').addEventListener('change',e=>{if(e.target.id==='filtercol'){let key=e.target.value;let vals=key?[...new Set(S.rows.map(r=>r[key]))]:[];if(vals.length>3000){option('filterval',[''],'');message('Choose a filter column with up to 3,000 distinct values.')}else option('filterval',['',...vals.filter(Boolean)],'')}refresh()});$('dataset').onchange=()=>selectExample($('dataset').value).catch(note);
$('import').onchange=async e=>{try{let f=e.target.files[0];if(!f)return;if(f.size>20e6)throw Error('Use a table under 20 MB or prepare a subset in Processing.');let d=parse(await f.text());if(d.rows.length>75000)throw Error('The interactive preview supports up to 75,000 rows.');let a={key:'imported',assay:S.assay,title:f.name,kind:'scatter',x:d.cols[0],y:d.cols[1],unit:d.cols[1],species:'Imported table',detail:'User-supplied measurements · '+d.rows.length.toLocaleString()+' rows. Source units follow the selected columns.'};const fields=specimenFields(d.cols);a.samples=[...new Map(d.rows.map(r=>{let sample={sample_type:r[fields.type]||'Unreported',stage:r[fields.stage]||''};return [JSON.stringify(sample),sample]})).values()];
 if(fields.cx&&fields.cy&&d.cols.includes('bin_x_kb')&&d.cols.includes('bin_y_kb')&&d.cols.includes('contact'))Object.assign(a,{kind:'heatmap',x:'bin_x_kb',y:'bin_y_kb',value:'contact',unit:'Contact signal'});
 S.importTable=d;S.imported=a;await assay(S.assay,'imported')}catch(er){note(er)}e.target.value=''};
$('overlay').onchange=async e=>{try{let files=Array.from(e.target.files);if(!files.length)return;if((S.overlay||[]).length+files.length>3)throw Error('Select up to three comparison tracks.');let pending=[];for(let f of files){if(f.size>8e6)throw Error('Use a regional overlay under 8 MB.');
 let s=opts();if(s.kind!=='line'||s.norm!=='Original')throw Error('Choose a line plot in original units before adding a track.');let d=parse(await f.text());let need=[s.x,'signal','unit','coordinate_system'];if(!need.every(v=>d.cols.includes(v)))throw Error('Overlay columns required: '+need.join(', ')+'. Use the same assembly and X-coordinate units.');
 let coords=new Set(d.rows.map(r=>r.coordinate_system));let expected=currentCoordinates(S.current)||S.rows[0].coordinate_system;
 if(!expected||coords.size!==1||!coords.has(expected)||(!currentCoordinates(S.current)&&S.rows.some(r=>r.coordinate_system!==expected)))throw Error('Coordinate system must match: '+(expected||'provide coordinate_system in the base table')+'.');
 if(!d.rows.every(r=>number(r[s.x])!==null&&number(r.signal)!==null)||new Set(d.rows.map(r=>r.unit)).size!==1)throw Error('Overlay X and signal must be numeric with one shared unit.');
 if(d.rows.some((r,i)=>i>0&&Number(r[s.x])<Number(d.rows[i-1][s.x])))throw Error('Sort each overlay by coordinate.');pending.push({rows:d.rows,name:f.name,unit:d.rows[0].unit,x:s.x,field:'signal'});} S.overlay=[...(S.overlay||[]),...pending];await plot()
 }catch(er){note(er)}e.target.value=''};
$('clear-overlay').onclick=()=>{S.overlay=[];refresh()};
function matchedAssay(r,a){
 let z=r.assays.toLowerCase();if(!a)return true;
 if(a==='Bulk RNA-seq')return /(^|[^a-z])rna-seq/.test(z);if(a==='ATAC-seq')return /(^|[^a-z])atac-seq/.test(z);
 if(a==='scRNA-seq')return /sc(?:-|\/)?rna-seq|snrna-seq/.test(z);if(a==='Hi-C')return /hi-?c|pico-c|micro-c/.test(z);
 return z.includes(a.toLowerCase())
}
function catalog(){
 let q=$('query').value.toLowerCase().trim(),a=$('cat-assay').value,sp=$('species').value,v=$('avail').value;let listed=S.catalogue.filter(r=>(!sp||r.species.includes(sp))&&matchedAssay(r,a)&&(!$('cat-specimen').value||Object.entries(r.sampleTypes||{}).some(([species,types])=>(!sp||sp===species)&&types.includes($('cat-specimen').value)))&&(!q||[r.id,r.title,r.context,r.assays,...r.aliases,...r.species].join(' ').toLowerCase().includes(q))&&(!v||v==='parent'&&r.container||v==='files'&&r.files.length||v==='studio'&&r.examples.length));
 $('cat-summary').textContent=listed.length+' catalogue records · '+S.inventory.publicRuns.toLocaleString()+' distinct archive runs in the full index. Parent series and reused projects can overlap.';
 $('cat-body').replaceChildren(...listed.map(r=>{let tr=el('tr'),c=el('td');c.append(link(r.id,r.url),el('small',r.title));if(r.aliases.length)c.append(el('small',r.aliases.join(' · ')));if(r.publication)c.append(link('Publication ↗',r.publication));if(r.container)c.append(el('em','Parent / container'));let sp=el('td',r.species.join(' · ')||'See archive'),ax=el('td',r.assays);ax.append(el('small',r.context));let ts=[...new Set(Object.values(r.sampleTypes||{}).flat())];if(ts.length)ax.append(el('small','Sample types · '+ts.join(', ')));let ev=el('td',r.files.join(' · ')||'Archive record');ev.append(el('small',r.runRecords+' indexed runs · '+r.onCluster+' with observed files'));if(r.note){let d=el('details');d.append(el('summary','Study notes'),el('p',r.note));ev.append(d)}r.examples.forEach(d=>{let b=el('button','Plot '+d.assay);b.onclick=async()=>{location.hash='studio';await assay(d.assay,d.key)};ev.append(b)});tr.append(c,sp,ax,ev);return tr}));}
async function gz(name){let buf=new Uint8Array(await (await get(name)).arrayBuffer());if(buf[0]===31&&buf[1]===139){return await new Response(new Blob([buf]).stream().pipeThrough(new DecompressionStream('gzip'))).text()}return new TextDecoder().decode(buf)}
$('search-samples').onclick=async()=>{try{let q=$('sample-query').value.toLowerCase().trim();if(q.length<2)throw Error('Enter at least two characters.');S.indices??=await Promise.all(['public_runs.tsv.gz','public_samples.tsv.gz'].map(async n=>parse(await gz(n))));let all=[];S.indices.forEach((t,i)=>{for(let r of t.rows)if(Object.values(r).join(' ').toLowerCase().includes(q))all.push([i,r])});let host=$('sample-results');host.replaceChildren(el('p',all.length+' matching membership records. Showing the first 100.'));let tbl=el('table');all.slice(0,100).forEach(([i,r])=>{let tr=el('tr'),id=i?r.GEO_sample:r.run,c=el('td');c.append(link(id,i?'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+id:'https://www.ebi.ac.uk/ena/browser/view/'+id));tr.append(c,el('td',i?r.GEO_series:r.study),el('td',i?r.Title:r.sample_title),el('td',i?r.Species_original:r.species),el('td',i?r.Tissue_original:[r.stage,r.tissue,r.sex,r.observed_files].filter(Boolean).join(' · ')));tbl.append(tr)});host.append(tbl)}catch(e){note(e)}};
function route(){let id=location.hash.slice(1);if(!['studio','catalogue','compute'].includes(id))id='studio';document.querySelectorAll('.view').forEach(v=>v.hidden=v.id!==id);document.querySelectorAll('nav a').forEach(a=>a.classList.toggle('active',a.hash==='#'+id));if(id==='studio'&&S.current&&window.Plotly)requestAnimationFrame(()=>Plotly.Plots.resize($('plot')).catch(()=>{}))}
window.addEventListener('hashchange',route);
async function init(){
 [S.examples,S.catalogue,S.inventory]=await Promise.all(['examples.json','catalogue.json','inventory.json'].map(async n=>await (await get(n)).json()));
 for(let r of S.catalogue){r.examples=S.examples.filter(d=>[r.id,...r.aliases].includes(d.source.split(/[=/]/).pop())||d.catalogueIds?.some(v=>[r.id,...r.aliases].includes(v)));r.examples=r.examples.filter((v,i,arr)=>arr.findIndex(x=>x.assay===v.assay)===i)}
 option('cat-assay',['',...assays]);$('cat-assay').options[0].text='All assays';option('species',['',...[...new Set(S.catalogue.flatMap(s=>s.species))].sort()]);$('species').options[0].text='All species';
 selectValues('cat-specimen',[...new Set(S.catalogue.flatMap(r=>Object.values(r.sampleTypes||{}).flat()))].sort(),'','All reported types');
 for(let id of ['query','cat-assay','species','cat-specimen','avail'])$(id).addEventListener('input',catalog);
 $('inventory').append(el('p',S.inventory.entries.toLocaleString()+' file and symlink entries inspected on '+S.inventory.date+'. Counts below are nonempty regular files by suffix or known result layout. Multiple files can represent the same library, including earlier processing attempts.'));
 for(let [k,n] of Object.entries(S.inventory.files)){let a=el('span',k+' · '+n.toLocaleString());a.className='chip';$('inventory').append(a)}
 [...assays,'TE annotation'].forEach((a,i)=>{let b=el('button'),c=el('i');c.style.background=inks[i]||'#7b6f3a';b.append(c,document.createTextNode(a));b.onclick=()=>assay(a).catch(note);$('assays').append(b)});
 catalog();route();await assay('Hi-C')
}
init().catch(note);
