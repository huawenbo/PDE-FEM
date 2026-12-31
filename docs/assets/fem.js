/* PDE-FEM browser companion. No dependencies; no network requests. */
(function(root){
'use strict';
const tuple=[.659027622374092,.231933368553031,.109039009072877];
const Q=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]].map(p=>p.map(i=>tuple[i]));
const GL=[0,-.538469310106,.538469310106,-.906179845939,.906179845939],GW=[.56888888889,.478628670499,.478628670499,.236926885056,.236926885056];
const cache=new Map();
const exact=(x,y)=>Math.exp(x+y);
function solve(N){
 if(cache.has(N))return cache.get(N);
 if(!Number.isInteger(N)||N<2||N>48)throw new RangeError('Choose an integer resolution between 2 and 48.');
 const n=N+1,m=n*n,h=2/N,area=h*h/2,points=[],tri=[],rhs=new Float64Array(m),rows=Array.from({length:m},()=>new Map());
 for(let j=0;j<n;j++)for(let i=0;i<n;i++)points.push([-1+i*h,-1+j*h]);
 for(let j=0;j<N;j++)for(let i=0;i<N;i++){const sw=j*n+i,ne=sw+n+1;tri.push([sw,ne,sw+n],[ne,sw,sw+1]);}
 const grad=[];
 for(const t of tri){
  const p=t.map(k=>points[k]);
  const g=t.map((_,a)=>[(p[(a+1)%3][1]-p[(a+2)%3][1])/(2*area),(p[(a+2)%3][0]-p[(a+1)%3][0])/(2*area)]);grad.push(g);
  for(let a=0;a<3;a++)for(let b=0;b<3;b++){const row=rows[t[a]],v=area*(g[a][0]*g[b][0]+g[a][1]*g[b][1]) + area*(a===b?2:1)/12;row.set(t[b],(row.get(t[b])||0)+v);}
  for(const q of Q){const s=-(area/6)*Math.exp(q.reduce((v,l,a)=>v+l*(p[a][0]+p[a][1]),0));for(let a=0;a<3;a++)rhs[t[a]]+=s*q[a];}
 }
 for(let i=0;i<N;i++)for(let b=0;b<5;b++){const xi=(1+GL[b])/2,x=points[i][0]+xi*h,v=-Math.exp(x-1)*h*GW[b]/2;rhs[i]+=v*(1-xi);rhs[i+1]+=v*xi;}
 const u=new Float64Array(m),ids=new Int32Array(m).fill(-1),free=[];
 for(let k=0;k<m;k++){const i=k%n,j=Math.floor(k/n);if(i===0||i===N||j===N)u[k]=exact(...points[k]);else {ids[k]=free.length;free.push(k);}}
 const dim=free.length,b=new Float64Array(dim),sp=[],di=[];
 for(let ii=0;ii<dim;ii++){
  const k=free[ii],row=[];b[ii]=rhs[k];
  for(const [l,v] of rows[k]){if(ids[l]<0)b[ii]-=v*u[l];else row.push([ids[l],v]);}
  sp.push(row);di.push(1/rows[k].get(k));
 }
 // Eliminate prescribed nodes first, leaving a symmetric positive-definite system.
 // Diagonally preconditioned CG is only the browser's solver; MATLAB uses backslash.
 const dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0);
 const x=new Float64Array(dim),r=b.slice(),z=r.map((v,i)=>v*di[i]),p=z.slice(),ap=new Float64Array(dim);
 const tol=1e-12*Math.max(1,Math.sqrt(dot(b,b)));let rz=dot(r,z),it=0;
 for(;it<5*dim&&Math.sqrt(dot(r,r))>tol;it++){
   for(let j=0;j<dim;j++)ap[j]=sp[j].reduce((s,[k,v])=>s+v*p[k],0);
   const a=rz/dot(p,ap);for(let j=0;j<dim;j++){x[j]+=a*p[j];r[j]-=a*ap[j];z[j]=r[j]*di[j];}
   const rz1=dot(r,z);for(let j=0;j<dim;j++)p[j]=z[j]+(rz1/rz)*p[j];rz=rz1;
 }
 free.forEach((k,i)=>u[k]=x[i]);
 let e0=0,e1=0;
 for(let ti=0;ti<tri.length;ti++){
  const t=tri[ti],g=grad[ti],ux=t.reduce((s,k,a)=>s+u[k]*g[a][0],0),uy=t.reduce((s,k,a)=>s+u[k]*g[a][1],0);
  for(const q of Q){const truth=Math.exp(t.reduce((v,k,a)=>v+q[a]*(points[k][0]+points[k][1]),0)),uh=t.reduce((v,k,a)=>v+q[a]*u[k],0);e0+=area/6*(truth-uh)**2;e1+=area/6*((truth-ux)**2+(truth-uy)**2);}
 }
 const res={N,h,u,tri,points,free:dim,rows,l2:Math.sqrt(e0),semi:Math.sqrt(e1),h1:Math.sqrt(e0+e1),iterations:it,relres:Math.sqrt(dot(r,r))/Math.sqrt(dot(b,b))};cache.set(N,res);return res;
}
function sample(s,x,y){let xx=Math.max(0,Math.min(s.N,(x+1)/s.h)),yy=Math.max(0,Math.min(s.N,(y+1)/s.h));const i=Math.min(s.N-1,Math.floor(xx)),j=Math.min(s.N-1,Math.floor(yy)),a=xx-i,b=yy-j,n=s.N+1,k=i+n*j,u=s.u;return a>=b?(1-a)*u[k]+(a-b)*u[k+1]+b*u[k+n+1]:(1-b)*u[k]+(b-a)*u[k+n]+a*u[k+n+1];}
root.FEM={solve,sample,exact};
})(typeof globalThis==='object'?globalThis:this);
