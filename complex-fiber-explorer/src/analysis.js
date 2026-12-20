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
// Cauchy-Riemann for u(x,y)+iv(x,y): exact derivatives (symbolic), not finite differences
function crExact(au,av,D,m=9){
 const gu=[0,1].map(k=>diff(au,k)),gv=[0,1].map(k=>diff(av,k)),r1=M.B('-',gu[0],gv[1]),r2=M.B('+',gu[1],gv[0]),nm=['x','y'];
 const sym=[r1,r2].every(r=>r[0]==='n'&&r[1][0]===0&&r[1][1]===0),c=[r1,r2,gu[0],gu[1],gv[0],gv[1]].map(compile);
 let max=-1,n=0,at=null;
 for(let i=0;i<m;i++)for(let j=0;j<m;j++){
  const X=[-D+2*D*(i+.5)/m,0],Y=[-D+2*D*(j+.5)/m,0],v=c.map(h=>h(X,Y)[0]);
  const e=Math.max(Math.abs(v[0]),Math.abs(v[1]))/(1+Math.abs(v[2])+Math.abs(v[3])+Math.abs(v[4])+Math.abs(v[5]));
  if(Number.isFinite(e)){n++;if(e>max){max=e;at=[X[0],Y[0]]}}
 }
 return{sym,n,max:n?max:NaN,at,txt:[M.show(r1,nm),M.show(r2,nm)]};
}
function test6(){
 const A=make(null,'A'),Za=ast('z^2'),fz=compile(Za),fd=compile(diff(Za,0));
 fz.r=q=>{const y=fz([q[0],q[1]]);return[y[0]-q[2],y[1]-q[3]]};
 fz.dr=q=>{const m=A.n,b=mul(fd([q[0],q[1]]),[m[0],m[1]]);return[b[0]-m[2],b[1]-m[3]]};
 const r1=intersect(A,[.3,.33,.24],fz,4,1e-12),r2=intersect(A,[0,.25,0],fz,4,1e-12),r3=intersect(A,[.3,.33,.24],fz,4,1e-7,200);
 const XY=['x','y'],c1=crExact(ast('x^2-y^2',XY),ast('2*x*y',XY),2),c2=crExact(ast('sin(x)*cosh(y)',XY),ast('cos(x)*sinh(y)',XY),2),c3=crExact(ast('x',XY),ast('-y',XY),2);
 const G=ast('w^2-z',['z','w']),pg=compile(G),S2=M.sol(pg,2,6,G);
 return[
 ['磨き（Gauss–Newton）: 単根の t 誤差 < 1e-13',r1.roots.length===1&&Math.abs(r1.roots[0].t-Math.SQRT2*.235)<1e-13&&r1.roots[0].slope>.1],
 ['重根（P=(0,¼,0)）: |C′|≈0 を検出し残差 < 1e-12',r2.roots.length===1&&r2.roots[0].slope<1e-4&&r2.roots[0].err<1e-12],
 ['探索解像度 N=200 でも同じ根を検出',r3.roots.length===1&&Math.abs(r3.roots[0].t-Math.SQRT2*.235)<1e-9],
 ['CR（解析）: z² は記号的に成立、sin z は厳密微分で残差 < 1e-12、z̄ は不成立',c1.sym&&c2.max<1e-12&&!c3.sym&&c3.max>.1],
 ['陰関数: 解析的 Newton で全点 |g| < 1e-12',S2.length>20&&S2.every(q=>Math.hypot(...pg([q[0],q[1]],[q[2],q[3]]))<1e-12)]];
}
const ad=(p,q)=>p.map((x,i)=>x+q[i]),sk=(p,k)=>p.map(x=>x*k),sb=(p,q)=>[p[0]-q[0],p[1]-q[1]],ad2=(p,q)=>[p[0]+q[0],p[1]+q[1]];
// u+iv input: rank drop of the real 3x2 Jacobian (T1 x T2 = 0); Gauss-Newton with exact first and second derivatives
function singularUV(F,au,av,D){
 const C=[0,1,2,3].map(j=>F.B.map(r=>r[j])),E=[au,av].map(e=>[0,1].map(k=>diff(e,k)));
 const d1=E.map(r=>r.map(compile)),d2=E.map(r=>r.map(g=>[0,1].map(k=>compile(diff(g,k))))),fu=compile(au),fv=compile(av),ev=(h,x,y)=>h([x,0],[y,0])[0],pts=[];
 const st=(x,y)=>{
  const g=[0,1].map(c=>[0,1].map(k=>ev(d1[c][k],x,y)));
  const T1=ad(C[0],ad(sk(C[2],g[0][0]),sk(C[3],g[1][0]))),T2=ad(C[1],ad(sk(C[2],g[0][1]),sk(C[3],g[1][1])));
  const J=[0,1].map(k=>{const h=[0,1].map(c=>[0,1].map(d=>ev(d2[c][d][k],x,y)));
   return ad(cross(ad(sk(C[2],h[0][0]),sk(C[3],h[1][0])),T2),cross(T1,ad(sk(C[2],h[0][1]),sk(C[3],h[1][1]))))});
  return{Phi:cross(T1,T2),J};
 };
 for(let i=0;i<=6;i++)for(let j=0;j<=6;j++){
  let x=-D+2*D*i/6,y=-D+2*D*j/6;
  for(let it=0;it<60;it++){const{Phi,J}=st(x,y),a=dot(J[0],J[0]),b=dot(J[0],J[1]),d=dot(J[1],J[1]),r0=dot(J[0],Phi),r1=dot(J[1],Phi),det=a*d-b*b;
   if(!(Math.abs(det)>1e-18))break;const dx=(d*r0-b*r1)/det,dy=(a*r1-b*r0)/det;if(!Number.isFinite(dx+dy))break;x-=dx;y-=dy;if(Math.hypot(dx,dy)<1e-14)break}
  const res=nrm(st(x,y).Phi),q=[x,y,ev(fu,x,y),ev(fv,x,y)];
  if(res<1e-10&&q.every(Number.isFinite)&&Math.abs(x)<=2*D&&Math.abs(y)<=2*D&&pts.every(p=>nrm(p.q.map((v,i)=>v-q[i]))>1e-6)){const P=apply(F,q),p0=base(F,P);pts.push({q,P,t:dot(q.map((v,i)=>v-p0[i]),F.n),res})}
 }
 return{pts};
}
// implicit g(z,w)=0: n in tangent plane <=> g_z*α+g_w*β=0. Newton on (g, dg(n)) in C^2, seeded from surface points
function singularImplicit(F,A,seeds){
 const n=F.n,al=[n[0],n[1]],be=[n[2],n[3]],gz=diff(A,0),gw=diff(A,1),g=compile(A),c=[gz,gw,diff(gz,0),diff(gz,1),diff(gw,1)].map(compile);
 const ev=(Z,W)=>{const[p,q,zz,zw,ww]=c.map(h=>h(Z,W));return{S:[g(Z,W),ad2(mul(p,al),mul(q,be))],J:[[p,q],[ad2(mul(zz,al),mul(zw,be)),ad2(mul(zw,al),mul(ww,be))]]}};
 const sc=seeds.map(q=>({q,s:Math.hypot(...ev([q[0],q[1]],[q[2],q[3]]).S[1])})).sort((p,q)=>p.s-q.s).slice(0,40),pts=[];
 for(const{q}of sc){
  let Z=[q[0],q[1]],W=[q[2],q[3]];
  for(let k=0;k<50;k++){const{S,J}=ev(Z,W),det=sb(mul(J[0][0],J[1][1]),mul(J[0][1],J[1][0])),e1=div(sb(mul(S[0],J[1][1]),mul(J[0][1],S[1])),det),e2=div(sb(mul(J[0][0],S[1]),mul(S[0],J[1][0])),det);
   if(![...e1,...e2].every(Number.isFinite))break;Z=sb(Z,e1);W=sb(W,e2);if(Math.hypot(...e1,...e2)<1e-14)break}
  const{S}=ev(Z,W),qq=[Z[0],Z[1],W[0],W[1]];
  if(Math.hypot(...S[0],...S[1])<1e-10&&qq.every(v=>Math.abs(v)<20)&&pts.every(p=>nrm(p.q.map((v,i)=>v-qq[i]))>1e-6)){const P=apply(F,qq),p0=base(F,P);pts.push({q:qq,P,t:dot(qq.map((v,i)=>v-p0[i]),F.n),res:Math.hypot(...S[0],...S[1])})}
 }
 return{pts};
}
function test7(){
 const near=(a,b,e=1e-9)=>a.every((x,i)=>Math.abs(x-b[i])<e),P=[.7,-1.3,2.1];
 const Ms=[[1,0,0,-1,0,1,0,-1,0,0,1,0],[1,2,0,1,0,1,3,-1,2,0,1,4],[1,0,0,0,0,1,1,0,0,0,0,1]],Fs=Ms.map(x=>make(null,'M',x));
 let bad=false;try{make(null,'M',[1,2,3,4,2,4,6,8,0,0,1,0])}catch{bad=true}
 const fz=compile(ast('z^2')),s1=M.slice(fz,0,1,2,40),s2=M.slice(fz,2,.5,2,40);
 return[
 ['一般行列: F(n)=0、F(p₀+tn)=P、p₀⟂n',Fs.every(F=>near(apply(F,F.n),[0,0,0])&&[-3,0,2.5].every(t=>near(apply(F,M.point(F,P,t)),P))&&Math.abs(dot(base(F,P),F.n))<1e-9)],
 ['斜交射影の例: 核 ∥ (1,1,0,1)',Math.abs(Math.abs(dot(Fs[0].n,[1,1,0,1]))/Math.sqrt(3)-1)<1e-12],
 ['階数3未満の行列を拒否',bad],
 ['断面 a=1: 全端点が (1, y, 1−y², 2y) 上、精度 < 1e-12',s1.length>20&&s1.every(sg=>sg.every(q=>Math.abs(q[0]-1)<1e-12&&Math.abs(q[2]-(1-q[1]*q[1]))<1e-12&&Math.abs(q[3]-2*q[1])<1e-12))],
 ['断面 c=0.5（等高線）: 全端点で |u−0.5| < 1e-12',s2.length>20&&s2.every(sg=>sg.every(q=>Math.abs(q[2]-.5)<1e-12))]];
}
function test8(){
 const near=(x,y,e=1e-8)=>x.every((v,i)=>Math.abs(v-y[i])<e),A=make(null,'A'),XY=['x','y'];
 const u1=singularUV(A,ast('x^2-y^2',XY),ast('2*x*y',XY),2);
 const G=ast('w^2-z',['z','w']),im=singularImplicit(A,G,M.sol(compile(G),2,8,G)),p=im.pts[0]||{q:[9,9,9,9],P:[9,9,9]};
 return[
 ['u,v 入力の特異点: 正則版と一致（z*=i/2, P*=(0,¼,0)）',u1.pts.length===1&&near(u1.pts[0].q,[0,.5,-.25,0])&&near(u1.pts[0].P,[0,.25,0])],
 ['陰関数 w²=z の特異点: z=−¼, w=−i/2, P*=(−¼,0,−½)',im.pts.length===1&&near(p.q,[-.25,0,0,-.5])&&near(p.P,[-.25,0,-.5])]];
}
Object.assign(M,{singular,rankInd,compare,crExact,singularUV,singularImplicit});
const st=M.selfTest;M.selfTest=()=>st().concat(test5(),test6(),test7(),test8());
})(typeof M!=='undefined'?M:require('./math.js'));
