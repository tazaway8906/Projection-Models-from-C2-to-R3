// Phase 5: derivative-based analysis of the projected graph Γ_f (explicit holomorphic mode). No DOM.
(function(M){
const{dot,apply,base,make,compile,diff,ast,intersect}=M,mul=M.OP['*'],div=M.OP['/'];
const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]],nrm=a=>Math.hypot(...a);
const dd=A=>{const d1=diff(A,0);return[compile(A),compile(d1),compile(diff(d1,0))]};
// sin(angle) between the two columns of d(F|Γ) at z; 0 <=> rank drop
function rankInd(F,d1,z){const p=d1(z),c1=apply(F,[1,0,p[0],p[1]]),c2=apply(F,[0,1,-p[1],p[0]]);return nrm(cross(c1,c2))/(nrm(c1)*nrm(c2)||1)}
function detail(F,[f,d1,d2],z,al,be){
 const w=f(z),q=[z[0],z[1],w[0],w[1]],P=apply(F,q),p0=base(F,P),n=F.n,t=dot(q.map((x,i)=>x-p0[i]),n);
 const fp=d1(z),fpp=d2(z),om=mul(fpp,mul(al,al)),r=mul(fp,al);
 // cross-cap 2-jet condition: F(0,ω), F(0,iω), F(i·n) linearly independent (ω=f''α²)
 const v1=apply(F,[0,0,om[0],om[1]]),v2=apply(F,[0,0,-om[1],om[0]]),v3=apply(F,[-n[1],n[0],-n[3],n[2]]);
 return{z,w,q,P,t,fpp,res:Math.hypot(r[0]-be[0],r[1]-be[1]),rank:rankInd(F,d1,z),det:dot(v1,cross(v2,v3))/(nrm(v1)*nrm(v2)*nrm(v3)||1)};
}
// singular points of F|Γ: exactly f'(z)=β/α (α≠0). Located numerically by Newton from a 7x7 seed grid.
function singular(F,A,D){
 const n=F.n,al=[n[0],n[1]],be=[n[2],n[3]];
 if(nrm(al)<1e-12)return{al,be,noAlpha:true,pts:[]};
 const c=div(be,al),fs=dd(A),d1=fs[1],d2=fs[2],pts=[],G=6;
 for(let i=0;i<=G;i++)for(let j=0;j<=G;j++){
  let z=[-D+2*D*i/G,-D+2*D*j/G];
  for(let k=0;k<60;k++){const h=d1(z),s=div([h[0]-c[0],h[1]-c[1]],d2(z));if(!s.every(Number.isFinite))break;z=[z[0]-s[0],z[1]-s[1]];if(nrm(s)<1e-14)break}
  const h=d1(z);
  if(Math.hypot(h[0]-c[0],h[1]-c[1])<1e-9&&Math.abs(z[0])<=2*D&&Math.abs(z[1])<=2*D&&pts.every(p=>Math.hypot(p.z[0]-z[0],p.z[1]-z[1])>1e-6))pts.push(detail(F,fs,z,al,be));
 }
 return{al,be,c,pts};
}
// same graph point (z,f(z)) projected along several kernels (orthogonal projections)
function compare(A,z,vs,R,D){
 const f=compile(A),w=f(z),q=[z[0],z[1],w[0],w[1]];
 return vs.map(v=>{const F=make(v,'o');return{v,sing:singular(F,A,D).pts.length,hits:intersect(F,apply(F,q),f,R).roots.length}});
}
function test5(){
 const near=(a,b,e=1e-9)=>a.every((x,i)=>Math.abs(x-b[i])<e),A=make(null,'A'),Z=ast('z^2'),sg=singular(A,Z,2);
 const p=sg.pts[0]||{z:[9,9],P:[9,9,9],t:9,rank:1,det:0};
 const fd=['z^3','e^z','sin(z)*cos(z)','1/z','sqrt(z)','z^2/(z+1)','tan(z)','sinh(z)+cosh(2*z)','log(z)','z^z','2^z-z'].every(s=>{
  const a=ast(s),f=compile(a),d=compile(diff(a,0)),h=1e-6,z=[.7,.4],u=f([z[0]+h,z[1]]),m=f([z[0]-h,z[1]]);
  return near(d(z),[(u[0]-m[0])/(2*h),(u[1]-m[1])/(2*h)],1e-5)});
 const ks=[[1,2,3,4],[0,1,-1,0],[1,0,0,0],[2,-1,.5,3]];for(let i=1;i<=10;i++)ks.push([Math.sin(i),Math.cos(2*i),Math.sin(3*i+1),Math.cos(5*i)]);
 const cub=ast('z^3+z'),okc=ks.every(v=>singular(make(v,'o'),cub,2).pts.every(s=>s.res<1e-9));
 const cmp=compare(Z,[.5,.2],[[0,1,-1,0],[0,0,1,0],[1,0,0,0]],4,2);
 return[
 ['記号微分: (z²)′ = 2*z',M.show(diff(Z,0))==='2*z'],
 ['記号微分 = 中心差分（11式）',fd],
 ['特異点 f′(z)=β/α: z=i/2, P=(0,¼,0), t=√2·3/8',sg.pts.length===1&&near(p.z,[0,.5])&&near(p.P,[0,.25,0])&&Math.abs(p.t-Math.SQRT2*.375)<1e-9],
 ['特異点で微分の階数が低下（sinθ≈0）、一般点では低下しない',p.rank<1e-9&&rankInd(A,compile(diff(Z,0)),[1,.3])>.01],
 ['f″≠0 のとき cross-cap の 2-jet 条件（|det|>0）',Math.abs(p.det)>1e-3],
 ['α=0 の核は特異点なし',singular(make([0,0,1,0],'o'),Z,2).noAlpha===true],
 ['z³+z: 任意の核で |f′α−β|<1e-9、基本射影で2点',okc&&singular(A,cub,2).pts.length===2],
 ['射影方向の比較: 同じグラフ点を必ず交点に含む',cmp.every(r=>r.hits>=1)&&cmp[0].sing===1&&cmp[1].sing===0]];
}
Object.assign(M,{singular,rankInd,compare});
const st=M.selfTest;M.selfTest=()=>st().concat(test5());
})(typeof M!=='undefined'?M:require('./math.js'));
