// GPU-independent visualization of the same model used by the 3D scene.
// Draw actual samples, never a preprogrammed traveling pulse. Model has no anatomical scale.
import {Cable} from './cable.js';
import {initMorphPortable} from './morph-portable.js?v=20261231';
const root=document.getElementById('portable');
export function bootPortable(reason='2D mode selected'){
 document.body.classList.add('portable-mode');root.hidden=false;
 const $=id=>document.getElementById(id), c=$('portablePlot'), ctx=c.getContext('2d');
 $('portableReason').textContent=reason;
 if(!ctx){$('pStatus').textContent='This browser cannot create a 2D canvas. The equations and evidence links remain available.';return;}
 let sample=[],model=null,idx=0,playing=false,last=0,simCursor=0,generation=0,raf=0,map=null;
 const step=.05, duration=16, L=74,R=25,colors=['#51d890','#72b6ff','#ffcc63','#f09bc5'];
 const maxV=45,minV=-85; const pos=(i)=>L+(c.width-L-R)*i/(model.N-1);
 const pal=v=>{const n=Math.max(0,Math.min(1,(v-minV)/(maxV-minV))); if(n<.45){const q=n/.45;return `rgb(${Math.round(25+30*q)},${Math.round(47+135*q)},${Math.round(99+123*q)})`;}const q=(n-.45)/.55;return `rgb(${Math.round(55+200*q)},${Math.round(182-75*q)},${Math.round(222-185*q)})`;};
 function draw(){
   const W=c.width,H=c.height;ctx.fillStyle='#0a1528';ctx.fillRect(0,0,W,H);
   ctx.font='15px system-ui';ctx.textAlign='left';ctx.lineWidth=1;ctx.fillStyle='#a8c0d9';
   ctx.fillText('A — Equivalent cable (colors = actual solved membrane voltage)',L,24);
   if(!model||!sample.length){ctx.fillText('Computing a fresh protocol…',L,70);return;}
   const row=sample[idx], sy=95, dx=pos(1)-pos(0);
   // The branches are a faint conceptual silhouette, not individually solved branches.
   const sx=pos(model.iS);ctx.strokeStyle='#72839a';ctx.lineWidth=4;ctx.lineCap='round';ctx.setLineDash([4,5]);
   for(const p of [[sx-125,50],[sx-100,142],[sx-180,132]]){ctx.beginPath();ctx.moveTo(sx-23,sy);ctx.quadraticCurveTo(sx-70,p[1],p[0],p[1]);ctx.stroke();}ctx.setLineDash([]);
   // Each rectangle spans one actual modeled compartment; the soma is shown enlarged.
   for(let i=0;i<model.N;i++){const t=model.type[i],h=t==='myelin'?21:t==='ais'?13:t==='dend'?12:8;ctx.fillStyle=pal(row.v[i]);ctx.fillRect(pos(i)-dx*.52,sy-h/2,dx+1,h);}
   ctx.strokeStyle='#6c8faf';ctx.lineWidth=1;
   for(let i=0;i<model.N;i++)if(model.type[i]==='myelin'){ctx.strokeRect(pos(i)-dx/2,sy-13,dx+1,26);}
   ctx.fillStyle=pal(row.v[model.iS]);ctx.strokeStyle='#b0d4f3';ctx.lineWidth=2;ctx.beginPath();ctx.ellipse(sx,sy,26,23,0,0,Math.PI*2);ctx.fill();ctx.stroke();
   ctx.fillStyle='#e3efff';ctx.font='13px system-ui';ctx.fillText('Dendrite tip',L,166);ctx.fillText('Soma',sx-20,166);ctx.fillText('Initial segment',sx+43,166);ctx.fillText('Axon end',W-105,166);
   const probe=[model.synI,model.iS,model.axonI(14),model.axonI(94)];
   probe.forEach((i,k)=>{ctx.strokeStyle=colors[k];ctx.lineWidth=1.5;ctx.beginPath();ctx.moveTo(pos(i),sy+24);ctx.lineTo(pos(i),sy+40);ctx.stroke();ctx.fillStyle=colors[k];ctx.fillRect(pos(i)-3,sy+40,6,6);});
   // Voltage scale and current display.
   const scaleX= W-250, scaleY=39;
   for(let k=0;k<170;k++){ctx.fillStyle=pal(minV+(maxV-minV)*k/169);ctx.fillRect(scaleX+k,scaleY,1.1,12);}
   ctx.fillStyle='#b8cde6';ctx.font='12px system-ui';ctx.fillText('-85 mV',scaleX,scaleY+27);ctx.fillText('+45 mV',scaleX+130,scaleY+27);
   // Spatial voltage × time heatmap: all actual values, with cursor at the current trace.
   const top=195, height=168, gridWidth=W-L-R, tm=sample.length-1;
   ctx.font='15px system-ui';ctx.fillStyle='#a8c0d9';ctx.fillText('B — Space × time voltage (all 141 compartments)',L,188);
   if(!map){const img=ctx.createImageData(model.N,sample.length);
   for(let j=0;j<sample.length;j++) for(let i=0;i<model.N;i++){const v=sample[j].v[i],q=Math.max(0,Math.min(1,(v-minV)/(maxV-minV))),a=(j*model.N+i)*4;let rgb;if(q<.45){let x=q/.45;rgb=[25+30*x,47+135*x,99+123*x];}else{let x=(q-.45)/.55;rgb=[55+200*x,182-75*x,222-185*x];}img.data[a]=rgb[0];img.data[a+1]=rgb[1];img.data[a+2]=rgb[2];img.data[a+3]=255;}
   map=document.createElement('canvas'); map.width=model.N;map.height=sample.length;map.getContext('2d').putImageData(img,0,0);}ctx.imageSmoothingEnabled=false;ctx.drawImage(map,L,top,gridWidth,height);ctx.imageSmoothingEnabled=true;
   ctx.textAlign='right';ctx.font='12px system-ui';for(let j=0;j<=4;j++){ctx.fillStyle='#b9d0e8';ctx.fillText((duration*j/4).toFixed(0)+' ms',L-8,top+height*j/4+4);}
   const cy=top+height*idx/Math.max(1,tm);ctx.strokeStyle='#fff';ctx.lineWidth=2;ctx.beginPath();ctx.moveTo(L,cy);ctx.lineTo(W-R,cy);ctx.stroke();
   // Synchronized temporal traces, model time independent of display frame rate.
   const y0=415,ph=145;ctx.textAlign='left';ctx.fillStyle='#a8c0d9';ctx.font='15px system-ui';ctx.fillText('C — Four probe voltages (mV)',L,398);
   const X=j=>L+gridWidth*j/Math.max(1,tm),Y=v=>y0+ph*(maxV-v)/(maxV-minV);
   ctx.strokeStyle='#253c58';ctx.lineWidth=1;ctx.font='12px system-ui';
   for(const v of [-80,-65,-40,0,40]){ctx.beginPath();ctx.moveTo(L,Y(v));ctx.lineTo(W-R,Y(v));ctx.stroke();ctx.textAlign='right';ctx.fillStyle='#a8c0d9';ctx.fillText(v,L-8,Y(v)+4);}
   for(let j=0;j<=4;j++){const x=L+gridWidth*j/4;ctx.strokeStyle='#253c58';ctx.beginPath();ctx.moveTo(x,y0);ctx.lineTo(x,y0+ph);ctx.stroke();ctx.textAlign='center';ctx.fillStyle='#a8c0d9';ctx.fillText((duration*j/4)+' ms',x,y0+ph+20);}
   probe.forEach((i,k)=>{ctx.strokeStyle=colors[k];ctx.lineWidth=2;ctx.beginPath();sample.forEach((a,j)=>{let x=X(j),y=Y(a.v[i]);j?ctx.lineTo(x,y):ctx.moveTo(x,y)});ctx.stroke();ctx.fillStyle=colors[k];ctx.beginPath();ctx.arc(X(idx),Y(row.v[i]),4,0,Math.PI*2);ctx.fill();});
   ctx.strokeStyle='#fff';ctx.lineWidth=1.5;ctx.beginPath();ctx.moveTo(X(idx),y0);ctx.lineTo(X(idx),y0+ph);ctx.stroke();
   $('pTime').textContent=(idx*step).toFixed(2)+' ms';$('pSoma').textContent=row.v[model.iS].toFixed(1)+' mV';
   $('pAIS').textContent=row.v[probe[2]].toFixed(1)+' mV';$('pEnd').textContent=row.v[probe[3]].toFixed(1)+' mV';
   $('pScrub').value=idx;
 }
 function stop(){cancelAnimationFrame(raf);playing=false;$('pPlay').textContent='Play';last=0;}
 function play(){if(!sample.length)return; if(idx===sample.length-1)idx=0;simCursor=idx*step;last=0;playing=true;$('pPlay').textContent='Pause';raf=requestAnimationFrame(frame);}
 function frame(now){if(!playing)return;if(!last)last=now;simCursor+=Math.min(.15,(now-last)/1000)*Number($('pSpeed').value);last=now;idx=Math.min(sample.length-1,Math.round(simCursor/step));draw();if(idx===sample.length-1){stop();return;}raf=requestAnimationFrame(frame);}
 async function run(){
   stop();const gen=++generation;$('pRun').disabled=true;$('pPlay').disabled=true;$('pNext').disabled=true;$('pPrev').disabled=true;$('pScrub').disabled=true;sample=[];map=null;idx=0;draw();
   const myelin=$('pGeometry').value==='myelin',syn=$('pStim').value==='synapse',mag=Math.max(0,Math.min(syn?100:240,Number($('pStrength').value)||0));$('pStrength').value=mag;
   model=new Cable({dendLen:70,axonLen:100,ais:[7.5,20],internodes:myelin?[[22,42],[44,64],[66,86]]:[]});
   try{
    model.step(2); if(syn)model.synapse(mag);else model.pulse(mag,1);
    sample.push({v:Float32Array.from(model.V)});
    for(let j=1;j<=Math.round(duration/step);j++){model.step(step);if(!model.V.every(Number.isFinite))throw Error('Non-finite model voltage');sample.push({v:Float32Array.from(model.V)});if(j%25===0){$('pStatus').textContent='Solving '+(j*step).toFixed(1)+' / '+duration+' simulated ms';await new Promise(requestAnimationFrame);if(gen!==generation)return;}}
    $('pStatus').textContent='Solved '+sample.length+' frames at 0.05 ms intervals; use the scrubber to inspect any state.';
    $('pScrub').max=sample.length-1;$('pScrub').disabled=false;$('pPlay').disabled=false;$('pNext').disabled=false;$('pPrev').disabled=false;draw();
    if(!matchMedia('(prefers-reduced-motion: reduce)').matches)play();
   }catch(e){sample=[];$('pStatus').textContent='Simulation stopped: '+e.message;}finally{$('pRun').disabled=false;}
 }
 $('pRun').onclick=run;$('pPlay').onclick=()=>playing?stop():play();
 $('pScrub').oninput=e=>{stop();idx=+e.target.value;draw();};$('pNext').onclick=()=>{stop();idx=Math.min(sample.length-1,idx+1);draw();};$('pPrev').onclick=()=>{stop();idx=Math.max(0,idx-1);draw();};
 $('pStim').onchange=()=>{const syn=$('pStim').value==='synapse';$('pStrength').max=syn?100:240;$('pStrength').value=syn?60:160;$('pUnit').textContent=syn?'mS/cm²':'µA/cm²';};
 $('pGeometry').value=new URLSearchParams(location.search).get('cell')==='da'?'bare':'myelin';
 document.addEventListener('visibilitychange',()=>{if(document.hidden)stop();});
 initMorphPortable().catch(e=>{$('pMorphMeta').textContent='Trace visualization unavailable: '+e.message;});
 run();
}
