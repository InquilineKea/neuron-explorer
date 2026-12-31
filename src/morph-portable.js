export async function initMorphPortable(){
 const $=id=>document.getElementById(id),cv=$('pMorph'),g=cv.getContext('2d');if(!g)return;
 let records=[],current=null,frame=0,rotating=false,last=0;
 const sources=[
 ['human','Human — Allen Cell Types Database'],['dopamine','Mouse — SNc dopamine, Henny archive'],['morph','NeuroMorpho.org reconstructions']];
 const results=await Promise.allSettled(sources.map(async ([file,label])=>{const r=await fetch('./assets/'+file+'.json');if(!r.ok)throw Error(file+' HTTP '+r.status);const d=await r.json();
  return file==='morph'?d.classes.flatMap(c=>c.neurons.map(n=>({file,label:c.label||c.key,n,source:d.source}))):d.neurons.map(n=>({file,label,n,source:d.source}));}));
 for(const r of results)if(r.status==='fulfilled')records.push(...r.value);
 if(!records.length){$('pMorphMeta').textContent='Local morphology data unavailable. Visit the source database directly.';return;}
 const groups=new Map();records.forEach((e,i)=>{let group=groups.get(e.label);if(!group){group=document.createElement('optgroup');group.label=e.label;groups.set(e.label,group);}const o=document.createElement('option');o.value=i;o.textContent=e.n.name+(e.file==='human'?' · layer '+e.n.layer:e.n.species?' · '+e.n.species:'');group.append(o);});
 const sel=$('pSpecimen');sel.replaceChildren(...groups.values());sel.disabled=false;const W=cv.width,H=cv.height;
 function render(){
  if(!current)return; const {n,radius,pts}=current;const az=Number($('pAz').value)*Math.PI/180,el=Number($('pEl').value)*Math.PI/180,z=Number($('pZoom').value),co=Math.cos(az),si=Math.sin(az),ca=Math.cos(el),sa=Math.sin(el),scale=(H/2-35)*z/radius;
  const xy=new Float32Array(pts.length*2);
  for(let i=0;i<pts.length;i++){const [type,x,y,z0,p]=pts[i];const xx=co*x+si*z0,zz=-si*x+co*z0; xy[i*2]=W/2+xx*scale;xy[i*2+1]=H/2-(ca*y-sa*zz)*scale;}
  g.fillStyle='#081425';g.fillRect(0,0,W,H);g.lineCap='round';
  for(const [type,col,w] of [[2,'#a4a3ac',.75],[3,'#4ce2f7',1.15],[4,'#ef8bc9',1.2],[1,'#f5c4a1',1]]){
   g.strokeStyle=col;g.lineWidth=w;g.beginPath();for(let i=0;i<pts.length;i++){const [t,x,y,z,p]=pts[i];if(t!==type||p<0||p>=pts.length)continue;g.moveTo(xy[p*2],xy[p*2+1]);g.lineTo(xy[i*2],xy[i*2+1]);}g.stroke();}
  g.fillStyle='#f5c4a1';g.beginPath();g.arc(W/2,H/2,Math.max(2,Math.min(14,(n.somaR||1)*scale)),0,2*Math.PI);g.fill();
  // sensible physical bar, units reflect rounded source coordinates rather than render width.
  const desired=100/scale, base=10**Math.floor(Math.log10(desired)),v=[1,2,5,10].map(f=>f*base).reduce((a,b)=>Math.abs(b-desired)<Math.abs(a-desired)?b:a);
  g.fillStyle='#e4efff';g.fillRect(25,H-32,v*scale,3);g.font='15px system-ui';g.fillText(v+' µm',25,H-40);g.fillStyle='#adbdcf';g.fillText('3D trace projection · '+pts.length.toLocaleString()+' retained points',25,25);
 }
 function load(){
  const e=records[Number(sel.value)];const {n,file,source}=e,s=n.swc,pts=[];let radius=1;
  for(let i=0;i<s.length;i+=6){const [t,x,y,z,r,p]=s.slice(i,i+6);if(![t,x,y,z,r,p].every(Number.isFinite))throw Error('Non-finite trace coordinate');pts.push([t,x,y,z,p]);radius=Math.max(radius,Math.hypot(x,y,z));}
  current={n,radius,pts};const region=n.area||n.region||'';
  $('pMorphMeta').textContent=[n.name,file==='human'?'Human':n.species,region,n.layer?'Layer '+n.layer:'',n.dendLen!=null?'Source dendritic path length: '+Number(n.dendLen).toLocaleString()+' µm':'',pts.length.toLocaleString()+' retained trace points',source,results.some(x=>x.status==='rejected')?'Some source collections failed to load.':''].filter(Boolean).join(' · ');
  const href=file==='human'?'https://celltypes.brain-map.org/experiment/electrophysiology/'+encodeURIComponent(n.id):'https://neuromorpho.org/neuron_info.jsp?neuron_name='+encodeURIComponent(n.name);
  $('pMorphSrc').href=href;
  render();
 }
 function stop(){rotating=false;cancelAnimationFrame(frame);$('pRotate').textContent='Rotate automatically';}
 function animate(t){if(!rotating)return;if(!last)last=t;let a=Number($('pAz').value)+Math.min(.1,(t-last)/1000)*20;last=t;if(a>180)a-=360;$('pAz').value=a;render();frame=requestAnimationFrame(animate);}
 $('pRotate').onclick=()=>{if(rotating){stop();return;}rotating=true;last=0;$('pRotate').textContent='Stop rotation';frame=requestAnimationFrame(animate);};
 sel.onchange=()=>{stop();load();};for(const id of ['pAz','pEl','pZoom'])$(id).oninput=()=>{stop();render();};
 $('pViewReset').onclick=()=>{stop();$('pAz').value=0;$('pEl').value=0;$('pZoom').value=1;render();};
 let drag=null;cv.addEventListener('pointerdown',e=>{stop();drag=[e.clientX,e.clientY];cv.setPointerCapture(e.pointerId);});
 cv.addEventListener('pointermove',e=>{if(!drag)return;let a=Number($('pAz').value)+(e.clientX-drag[0])*.35;a=((a+180)%360+360)%360-180;let b=Math.max(-90,Math.min(90,Number($('pEl').value)+(e.clientY-drag[1])*.35));$('pAz').value=a;$('pEl').value=b;drag=[e.clientX,e.clientY];render();});
 cv.addEventListener('pointerup',()=>{drag=null;});cv.addEventListener('pointercancel',()=>{drag=null;});
 document.addEventListener('visibilitychange',()=>{if(document.hidden)stop();});load();
}
