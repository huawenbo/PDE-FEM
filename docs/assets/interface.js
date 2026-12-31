/* UI for the local browser solution. SVG geometry is generated from solver output. */
(function(){'use strict';
const $=s=>document.querySelector(s),$$=s=>Array.from(document.querySelectorAll(s));
const S=globalThis.FEM, ns=[4,8,16,32],mini=S.solve(8);
const esc=s=>String(s);let scene=2,timer=null,sceneSeen=0;
const SC=['Triangulate','Assemble','Solution','Verify'],CN=['Each square splits into two triangles; the bottom edge carries the prescribed flux.','Each three-node element contributes a 3 × 3 block to a sparse global matrix.','The nodal coefficients lift a flat mesh into a piecewise-linear field.','Refining the mesh reduces both the field error and the gradient error.'];
const proj=(x,y,z)=>[265+(x-y)*89,225-(x+y+2)*27-z*14];const xy=p=>p.map(x=>x.toFixed(2)).join(',');
const mix=(a,b,t)=>a.map((x,i)=>Math.round(x+(b[i]-x)*t));const rgb=c=>'rgb('+c.join(',')+')';
const rgba=(a,b,t)=>rgb(mix(a,b,Math.min(1,Math.max(0,t))));
function line(a,b,stroke,w=1,extra=''){return '<line x1="'+a[0]+'" y1="'+a[1]+'" x2="'+b[0]+'" y2="'+b[1]+'" stroke="'+stroke+'" stroke-width="'+w+'" '+extra+'/>';}
function label(x,y,t,c='#a4c6bb',size=12,anchor='start'){return '<text x="'+x+'" y="'+y+'" fill="'+c+'" font-family="monospace" font-size="'+size+'" text-anchor="'+anchor+'">'+t+'</text>';}
function buildScene(k){
 scene=k;const svg=$('#sceneSvg');let g='<title>'+SC[k]+'</title>';
 for(let y=15;y<265;y+=25)for(let x=15;x<520;x+=25)g+='<circle cx="'+x+'" cy="'+y+'" r=".65" fill="#597178" opacity=".55"/>';
 if(k===3){
  g+=label(25,37,'REFINEMENT CHECK','#a7d4c2',12)+label(25,57,'Computed quadrature norms','#bed7ce',11);
  const data=ns.map(S.solve),xx=i=>85+i*114,yy=v=>80+(Math.log10(2)-Math.log10(v))*39;
  for(const v of [1,.1,.01])g+=line([75,yy(v)],[442,yy(v)],'#436466',1,'stroke-dasharray="3 3"')+label(65,yy(v)+4,String(v),'#aec9c1',11,'end');
  for(const [key,col] of [['l2','#99d7bd'],['semi','#f0bd81']]){const pts=data.map((s,i)=>[xx(i),yy(s[key])]);g+='<polyline points="'+pts.map(xy).join(' ')+'" fill="none" stroke="'+col+'" stroke-width="2.5"/>';pts.forEach(([x,y])=>{g+='<circle cx="'+x+'" cy="'+y+'" r="4" fill="'+col+'"/>';});}
  data.forEach((s,i)=>g+=label(xx(i),218,'N='+s.N,'#c0d5c9',11,'middle'));
  g+=label(60,250,'● L² field error','#99d7bd',12)+label(246,250,'● Gradient error','#f0bd81',12);
 }else if(k===1){
   g+=label(24,34,'LOCAL ELEMENT','#a7d4c2',12)+label(286,34,'GLOBAL NONZEROS','#a7d4c2',12);
   const p=[[42,171],[160,178],[140,76]];g+='<polygon points="'+p.map(xy).join(' ')+'" fill="#285b55" stroke="#8ad4b8" stroke-width="2"/>';
   p.forEach(([x,y],i)=>{g+='<circle cx="'+x+'" cy="'+y+'" r="5" fill="#ffc984"/>'+label(x-3,y+23,'i'+(i+1),'#f3dec5',12);});
   g+=label(28,222,'3 local degrees of freedom','#c8dcd4',11)+line([178,140],[254,140],'#a6c9ba',2)+line([244,133],[254,140],'#a6c9ba',2)+line([244,147],[254,140],'#a6c9ba',2);
   let bx=282,by=51,sz=179,step=sz/mini.u.length;g+='<rect x="'+bx+'" y="'+by+'" width="'+sz+'" height="'+sz+'" fill="#0f232c" stroke="#64827c"/>';
   mini.rows.forEach((row,i)=>{for(const [j,v] of row)if(Math.abs(v)>1e-15)g+='<rect x="'+(bx+j*step)+'" y="'+(by+i*step)+'" width="'+(step*.94)+'" height="'+(step*.94)+'" fill="'+(i===j?'#f3c384':'#96d9b9')+'"/>';});
   g+=label(283,250,'81 × 81 · before boundary data','#c8dcd4',11);
 }else{
   const P=(i,h)=>proj(...mini.points[i],h?mini.u[i]:0),pairs=mini.tri.map(t=>({t,d:t.reduce((s,i)=>s+mini.points[i][0]+mini.points[i][1],0)})).sort((a,b)=>b.d-a.d);
   if(k===2){const p=proj(1,1,0),q=proj(1,1,mini.u.at(-1));g+=line(p,q,'#59837d',1,'stroke-dasharray="3 3"');}
   for(const {t} of pairs){const v=t.reduce((s,i)=>s+mini.u[i]/3,0);const fill=k===2?rgba([31,64,73],[167,218,168],Math.sqrt(v/Math.exp(2))):'#22454c';
    g+='<polygon points="'+t.map(i=>xy(P(i,k===2))).join(' ')+'" fill="'+fill+'" stroke="'+(k===2?'#8dbbb1':'#71938d')+'" stroke-width=".85" stroke-linejoin="round"/>';}
   const ep=(i)=>P(i,k===2);let bpath='';for(let i=0;i<=8;i++)bpath+=(i?' L ':' M ')+xy(ep(i));g+='<path d="'+bpath+'" fill="none" stroke="#f3bd7e" stroke-width="2.5"/>';
   g+=label(...proj(1.10,-1.03,0),'x','#f4dbb7',14)+label(...proj(-1.10,1.08,0),'y','#dbebe2',14);
   if(k===0){g+=label(25,35,'UNIFORM P1 MESH','#a7d4c2',12)+label(26,54,'N = 8, 128 triangles','#a7c5bd',11);}
   else{g+=label(25,35,'FINITE ELEMENT FIELD','#a7d4c2',12)+label(26,54,'N = 8, uₕ(x, y)','#a7c5bd',11);}
   g+='<line x1="28" x2="46" y1="249" y2="249" stroke="#f3bd7e" stroke-width="3"/>'+label(54,253,'Neumann edge','#b4d3c9',11);
 }
 svg.innerHTML=g;svg.setAttribute('aria-label',SC[k]+'. '+CN[k]);$('#sceneState').textContent='0'+(k+1)+' / '+SC[k];$('#sceneLabel').textContent=CN[k];
 $$('[data-scene]').forEach(b=>b.setAttribute('aria-pressed',String(+b.dataset.scene===k)));
}
function stop(){clearInterval(timer);timer=null;$('#play').textContent='▶ Play';$('#play').setAttribute('aria-pressed','false');$('#play').setAttribute('aria-label','Play workflow sequence');}
$$('[data-scene]').forEach(b=>b.onclick=()=>{stop();buildScene(+b.dataset.scene)});
$('#play').onclick=()=>{if(timer){stop();return}buildScene((scene+1)%4);$('#play').textContent='Ⅱ Pause';$('#play').setAttribute('aria-pressed','true');$('#play').setAttribute('aria-label','Pause workflow sequence');timer=setInterval(()=>buildScene((scene+1)%4),2300);};
buildScene(2);
let s=mini,mode='numerical',sx=.2,sy=.1,mapState=null;
const canvas=$('#map'),ctx=canvas.getContext('2d');
const palette=[[28,57,76],[37,109,123],[80,163,150],[174,204,153],[243,222,154]],errpal=[[248,244,218],[247,214,158],[224,158,103],[183,101,79],[115,52,68]];
const color=(p,v)=>{let z=Math.max(0,Math.min(.999999,v))*(p.length-1),j=Math.floor(z);return mix(p[j],p[j+1],z-j);};
const fmt=(x)=>x.toPrecision(4),fmtv=x=>Math.abs(x)<1e-14?'0':x.toPrecision(5);
const box={x:51,y:22,b:366};let heat=null,heatKey='';
function buildHeat(){
 const key=s.N+mode;if(key===heatKey)return;heatKey=key;
 const pix=390,c=document.createElement('canvas');c.width=c.height=pix;const cc=c.getContext('2d'),im=cc.createImageData(pix,pix),vals=new Float64Array(pix*pix);
 let mx=0;
 for(let j=0;j<pix;j++)for(let i=0;i<pix;i++){const x=-1+2*(i+.5)/pix,y=1-2*(j+.5)/pix,ref=S.exact(x,y),val=mode==='exact'?ref:mode==='numerical'?S.sample(s,x,y):Math.abs(S.sample(s,x,y)-ref);vals[j*pix+i]=val;if(val>mx)mx=val;}
 const low=mode==='error'?0:Math.exp(-2),hi=mode==='error'?mx:Math.exp(2),pal=mode==='error'?errpal:palette;
 for(let k=0;k<vals.length;k++){const co=color(pal,(vals[k]-low)/(hi-low)),ii=k*4;im.data[ii]=co[0];im.data[ii+1]=co[1];im.data[ii+2]=co[2];im.data[ii+3]=255;}
 cc.putImageData(im,0,0);heat=c;mapState={low,hi};$('#minLabel').textContent=fmt(low);$('#maxLabel').textContent=fmt(hi);$('#ramp').style.background='linear-gradient(90deg,'+pal.map(rgb).join(',')+')';
}
function draw(){
 buildHeat();const W=468,H=440,dpr=2;
 if(canvas.width!==W*dpr){canvas.width=W*dpr;canvas.height=H*dpr;}
 const b=box,px=x=>b.x+(x+1)*b.b/2,py=y=>b.y+(1-y)*b.b/2;ctx.setTransform(dpr,0,0,dpr,0,0);ctx.clearRect(0,0,W,H);ctx.drawImage(heat,b.x,b.y,b.b,b.b);
 if($('#grid').checked){ctx.strokeStyle=mode==='error'?'rgba(56,62,55,.32)':'rgba(14,37,54,.43)';ctx.lineWidth=s.N>16?.45:.75;ctx.beginPath();for(let j=0;j<=s.N;j++){const v=-1+j*s.h;ctx.moveTo(px(-1),py(v));ctx.lineTo(px(1),py(v));ctx.moveTo(px(v),py(-1));ctx.lineTo(px(v),py(1));}for(let j=0;j<s.N;j++)for(let i=0;i<s.N;i++){const x=-1+i*s.h,y=-1+j*s.h;ctx.moveTo(px(x),py(y));ctx.lineTo(px(x+s.h),py(y+s.h));}ctx.stroke();}
 ctx.strokeStyle='#4c645c';ctx.lineWidth=1;ctx.strokeRect(b.x,b.y,b.b,b.b);
 ctx.font='12px monospace';ctx.fillStyle='#52625e';for(const x of [-1,-.5,0,.5,1]){ctx.textAlign='center';ctx.fillText(String(x),px(x),py(-1)+18);ctx.textAlign='right';ctx.fillText(String(x),px(-1)-9,py(x)+4);}
 ctx.font='italic 17px Georgia';ctx.textAlign='center';ctx.fillText('x',px(0),py(-1)+38);ctx.fillText('y',12,py(0));
 const ix=px(sx),iy=py(sy);ctx.beginPath();ctx.arc(ix,iy,5,0,2*Math.PI);ctx.lineWidth=3;ctx.strokeStyle='#203a43';ctx.stroke();ctx.strokeStyle='#fff';ctx.lineWidth=1.5;ctx.stroke();ctx.beginPath();ctx.arc(ix,iy,1.2,0,2*Math.PI);ctx.fillStyle='#fff';ctx.fill();
 $('#pxOut').textContent=sx.toFixed(2);$('#pyOut').textContent=sy.toFixed(2);const uh=S.sample(s,sx,sy),truth=S.exact(sx,sy);
 $('#probeVal').textContent='uₕ '+fmtv(uh)+' · u '+fmtv(truth)+' · |e| '+fmtv(Math.abs(uh-truth));
 $('#fieldName').textContent=({numerical:'Numerical field · uₕ',exact:'Exact field · u',error:'Absolute field error · |u − uₕ|'})[mode];canvas.setAttribute('aria-label',$('#fieldName').textContent+' on the square domain, N='+s.N+'. Use the two sliders for point values.');
 $('#triNum').textContent=s.tri.length;$('#freeNum').textContent=s.free;$('#hVal').textContent=s.h;$('#l2Val').textContent=fmt(s.l2);
}
$$('[data-mode]').forEach(b=>b.onclick=()=>{mode=b.dataset.mode;$$('[data-mode]').forEach(c=>c.setAttribute('aria-pressed',String(c===b)));draw();});
$$('[data-n]').forEach(b=>b.onclick=()=>{s=S.solve(+b.dataset.n);$$('[data-n]').forEach(c=>c.setAttribute('aria-pressed',String(c===b)));draw();});
$('#grid').onchange=draw;['px','py'].forEach(id=>$('#'+id).oninput=()=>{sx=+$('#px').value;sy=+$('#py').value;draw();});
canvas.onclick=ev=>{const r=canvas.getBoundingClientRect(),x=(ev.clientX-r.left)*468/r.width,y=(ev.clientY-r.top)*440/r.height,clamp=v=>Math.max(-1,Math.min(1,v));if(x<box.x||x>box.x+box.b||y<box.y||y>box.y+box.b)return;
 sx=Math.round(clamp((x-box.x)/box.b*2-1)*100)/100;sy=Math.round(clamp(1-(y-box.y)/box.b*2)*100)/100;$('#px').value=sx;$('#py').value=sy;draw();};draw();
function converge(){
 const data=ns.map(S.solve);let html='';
 data.forEach((s,i)=>{html+='<tr><th scope="row">'+s.N+'</th><td>'+fmt(s.l2)+'</td><td>'+fmt(s.semi)+'</td><td>'+(i?Math.log2(data[i-1].l2/s.l2).toFixed(2):'—')+'</td></tr>';});$('#dataRows').innerHTML=html;
 const x=i=>65+i*98,y=v=>24+(Math.log10(2)-Math.log10(v))*48;let svg='<title>Computed refinement errors</title>';
 for(const val of [1,.1,.01]){svg+=line([55,y(val)],[370,y(val)],'#d1dcd1',.8,'stroke-dasharray="3 3"')+label(46,y(val)+4,String(val),'#4e655b',12,'end');}
 for(const [key,col] of [['l2','#0d685e'],['semi','#ad5c23']]){const pts=data.map((s,i)=>[x(i),y(s[key])]);svg+='<polyline fill="none" stroke="'+col+'" stroke-width="2.5" points="'+pts.map(xy).join(' ')+'"/>';pts.forEach(([a,b])=>svg+='<circle cx="'+a+'" cy="'+b+'" r="4" fill="'+col+'"/>');}
 data.forEach((s,i)=>svg+=label(x(i),177,String(s.N),'#4e655b',12,'middle'));svg+=label(208,196,'N · subdivisions per side','#4e655b',11,'middle');$('#convSvg').innerHTML=svg;
}
converge();
})();
