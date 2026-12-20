const M=(()=>{
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0), add=(a,b,k=1)=>a.map((x,i)=>x+k*b[i]);
const h=Math.SQRT1_2, n0=[0,h,-h,0], E0=[[1,0,0,0],[0,h,h,0],[0,0,0,1]];
function kernel(v){
 const len=Math.hypot(...v);
 if(v.length!==4||!v.every(Number.isFinite)||!(len>1e-12))throw Error('核は零でない有限の実4成分で指定してください');
 const n=v.map(x=>x/len), c=dot(n,n0);
 const s=Math.abs(c)>1e-12?Math.sign(c):Math.sign(n.find(x=>Math.abs(x)>1e-12));
 return n.map(x=>x*s+0);
}
// minimal rotation n0→n applied to E0 (denominator ≥ 1 because n·n0 ≥ 0)
const basis=n=>E0.map(e=>add(e,add(n0,n),-dot(e,n)/(1+dot(n0,n))));
function det3(a,b,c){return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])}
function make(v,mode,Am){
 let n,B;
 if(mode==='M'){ // arbitrary real 3x4 matrix: kernel = generalized cross product of the rows (0 <=> rank<3)
  if(!Am||Am.length!==12||!Am.every(Number.isFinite))throw Error('行列は有限な実数12成分で指定してください');
  B=[0,1,2].map(i=>Am.slice(4*i,4*i+4));
  const c=[0,1,2,3].map(j=>(j%2?-1:1)*det3(...B.map(r=>r.filter((_,i)=>i!==j))));
  if(Math.hypot(...c)<=1e-10*B.reduce((p,r)=>p*Math.hypot(...r),1))throw Error('行列の階数が3未満です');
  n=kernel(c);
 }else{n=kernel(mode==='A'?[0,1,-1,0]:v);B=mode==='A'?[[1,0,0,0],[0,1,1,0],[0,0,0,1]]:basis(n)}
 return{mode,n,B,G:B.map(x=>B.map(y=>dot(x,y)))};
}
function solve3(G,P){ // Gaussian elimination with partial pivoting
 const a=G.map((r,i)=>[...r,P[i]]);
 for(let i=0;i<3;i++){let p=i;for(let r=i+1;r<3;r++)if(Math.abs(a[r][i])>Math.abs(a[p][i]))p=r;[a[i],a[p]]=[a[p],a[i]];
  for(let r=i+1;r<3;r++){const k=a[r][i]/a[i][i];for(let c=i;c<4;c++)a[r][c]-=k*a[i][c]}}
 const y=[0,0,0];for(let i=2;i>=0;i--){let s=a[i][3];for(let c=i+1;c<3;c++)s-=a[i][c]*y[c];y[i]=s/a[i][i]}return y;
}
const apply=(F,x)=>F.B.map(e=>dot(e,x));
// p0 = Aᵀ(AAᵀ)⁻¹P; AAᵀ is diagonal for both modes (general rank-3 maps need a 3×3 solve)
const base=(F,P)=>{const y=solve3(F.G,P);return F.B.reduce((p,e,i)=>add(p,e,y[i]),[0,0,0,0])};
const point=(F,P,t)=>add(base(F,P),F.n,t);
const polar=(re,im)=>{const abs=Math.hypot(re,im);return{re,im,abs,arg:abs<1e-12?null:Math.atan2(im,re)}};
function selfTest(){
 const near=(a,b)=>a.every((x,i)=>Math.abs(x-b[i])<1e-9);
 const vs=[[0,1,-1,0],[1,0,0,0],[0,0,0,1],[1,0,0,1],[1,2,3,4]];
 for(let i=1;i<=200;i++)vs.push([Math.sin(i),Math.sin(2.3*i),Math.cos(3.7*i),Math.sin(5.1*i+1)]);
 const Fs=[...vs.map(v=>make(v,'o')),make(null,'A')], P=[.7,-1.3,2.1], A=make(null,'A');
 const q=point(A,[0,.25,0],Math.SQRT2*(.5-.125));
 let zero=false;try{kernel([0,0,0,0])}catch{zero=true}
 return[
 ['指定した v が核: F(v)=0',vs.every(v=>near(apply(make(v,'o'),v),[0,0,0]))&&near(apply(A,[0,1,-1,0]),[0,0,0])],
 ['階数3（AAᵀ = I または diag(1,2,1)）',Fs.every(F=>F.G.every((r,i)=>near(r,[0,1,2].map(j=>i===j?(F.mode==='A'&&i===1?2:1):0))))],
 ['F(p₀+tn) = P',Fs.every(F=>[-5,0,3.2].every(t=>near(apply(F,point(F,P,t)),P)))],
 ['p₀ ⟂ 核',Fs.every(F=>Math.abs(dot(base(F,P),F.n))<1e-9)],
 ['v と非零実数倍は同じ射影',vs.every(v=>near(make(v,'o').B.flat(),make(v.map(x=>-3*x),'o').B.flat()))],
 ['標準テストの複素座標 (X+is, Y−s+iZ)',near(q,[0,.5,-.25,0])],
 ['零ベクトルを拒否',zero]];
}
// ---- Phase 3: safe complex expression parser (no eval), graph, fiber intersections ----
const mul=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]],div=(a,b)=>{const d=b[0]*b[0]+b[1]*b[1];return[(a[0]*b[0]+a[1]*b[1])/d,(a[1]*b[0]-a[0]*b[1])/d]};
const cexp=a=>{const r=Math.exp(a[0]);return[r*Math.cos(a[1]),r*Math.sin(a[1])]},clog=a=>[Math.log(Math.hypot(...a)),Math.atan2(a[1],a[0])];
const cpow=(a,b)=>{if(b[1]===0&&Number.isInteger(b[0])&&Math.abs(b[0])<=64){let r=[1,0];for(let i=0;i<Math.abs(b[0]);i++)r=mul(r,a);return b[0]<0?div([1,0],r):r}return a[0]===0&&a[1]===0?[0,0]:cexp(mul(b,clog(a)))};
const csin=a=>[Math.sin(a[0])*Math.cosh(a[1]),Math.cos(a[0])*Math.sinh(a[1])],ccos=a=>[Math.cos(a[0])*Math.cosh(a[1]),-Math.sin(a[0])*Math.sinh(a[1])];
const csinh=a=>[Math.sinh(a[0])*Math.cos(a[1]),Math.cosh(a[0])*Math.sin(a[1])],ccosh=a=>[Math.cosh(a[0])*Math.cos(a[1]),Math.sinh(a[0])*Math.sin(a[1])];
const FN={exp:cexp,log:clog,sin:csin,cos:ccos,sinh:csinh,cosh:ccosh,sqrt:a=>cpow(a,[.5,0]),tan:a=>div(csin(a),ccos(a)),tanh:a=>div(csinh(a),ccosh(a))};
const OP={'+':(a,b)=>[a[0]+b[0],a[1]+b[1]],'-':(a,b)=>[a[0]-b[0],a[1]-b[1]],'*':mul,'/':div,'^':cpow};
// ---- parser: source -> AST -> closures (no eval). The AST enables exact symbolic differentiation. ----
// nodes: ['n',[re,im]] constant | ['v',k] variable k | ['u',a] negation | ['b',op,l,r] | ['f',name,a]
function ast(src,nm=['z']){
 const raw=src.toLowerCase().replace(/\s+/g,'').match(/\d*\.?\d+(?:e[+-]?\d+)?|[a-z]+|./g)||[],t=[];
 const val=k=>/^[\d.]/.test(k)||k===')'||[...nm,'i','pi','e'].includes(k);
 for(const k of raw){if(t.length&&val(t[t.length-1])&&(/^[\d.a-z]/.test(k)||k==='('))t.push('*');t.push(k)}
 let p=0;const pk=()=>t[p],nx=()=>t[p++];
 const E=()=>{let a=T();while(pk()==='+'||pk()==='-')a=['b',nx(),a,T()];return a};
 const T=()=>{let a=U();while(pk()==='*'||pk()==='/')a=['b',nx(),a,U()];return a};
 const U=()=>{const k=pk();if(k==='-'){nx();return['u',U()]}if(k==='+'){nx();return U()}return W()};
 const W=()=>{const a=A();return pk()==='^'?(nx(),['b','^',a,U()]):a};
 const A=()=>{const k=nx();
  if(k===undefined)throw Error('式が途中で終わっています');
  if(k==='('){const a=E();if(nx()!==')')throw Error('括弧が閉じていません');return a}
  if(/^[\d.]/.test(k))return['n',[+k,0]];
  const j=nm.indexOf(k);if(j>=0)return['v',j];
  if(k==='i')return['n',[0,1]];if(k==='pi')return['n',[Math.PI,0]];if(k==='e')return['n',[Math.E,0]];
  if(FN[k]){if(nx()!=='(')throw Error(k+' の後に ( が必要です');const a=E();if(nx()!==')')throw Error('括弧が閉じていません');return['f',k,a]}
  throw Error('未対応の記号: '+k)};
 const r=E();if(p<t.length)throw Error('解釈できない記号: '+t[p]);return r;
}
function compile(a){
 const T=a[0];
 if(T==='n'){const c=a[1];return()=>c}
 if(T==='v')return a[1]===0?z=>z:(z,w)=>w;
 if(T==='u'){const x=compile(a[1]);return(z,w)=>{const v=x(z,w);return[-v[0],-v[1]]}}
 if(T==='b'){const o=OP[a[1]],x=compile(a[2]),y=compile(a[3]);return(z,w)=>o(x(z,w),y(z,w))}
 const fn=FN[a[1]],x=compile(a[2]);return(z,w)=>fn(x(z,w));
}
const parse=(src,nm)=>compile(ast(src,nm));
const isC=(a,c)=>a[0]==='n'&&a[1][0]===c&&a[1][1]===0,same=(a,b)=>JSON.stringify(a)===JSON.stringify(b),Z0=['n',[0,0]],num=c=>['n',[c,0]];
const U1=a=>isC(a,0)?Z0:['u',a],F1=(n,a)=>['f',n,a];
function B(o,l,r){ // smart constructor with trivial simplifications
 if(o==='+'){if(isC(l,0))return r;if(isC(r,0))return l;if(l[0]==='u'&&same(l[1],r))return Z0;if(r[0]==='u'&&same(r[1],l))return Z0}
 if(o==='-'){if(isC(r,0))return l;if(same(l,r))return Z0;if(isC(l,0))return['u',r]}
 if(o==='*'){if(isC(l,0)||isC(r,0))return Z0;if(isC(l,1))return r;if(isC(r,1))return l}
 if(o==='/'){if(isC(l,0))return Z0;if(isC(r,1))return l}
 if(o==='^'&&isC(r,1))return l;
 return['b',o,l,r];
}
function diff(a,k){ // d/d(variable k), exact
 switch(a[0]){
  case'n':return Z0;
  case'v':return a[1]===k?num(1):Z0;
  case'u':return U1(diff(a[1],k));
  case'f':{const x=a[2],d=diff(x,k),g={exp:()=>a,log:()=>B('/',num(1),x),sqrt:()=>B('/',num(1),B('*',num(2),a)),sin:()=>F1('cos',x),cos:()=>['u',F1('sin',x)],
   tan:()=>B('/',num(1),B('^',F1('cos',x),num(2))),sinh:()=>F1('cosh',x),cosh:()=>F1('sinh',x),tanh:()=>B('/',num(1),B('^',F1('cosh',x),num(2)))}[a[1]]();
   return B('*',g,d)}
  default:{const[,o,l,r]=a,dl=diff(l,k),dr=diff(r,k);
   if(o==='+'||o==='-')return B(o,dl,dr);
   if(o==='*')return B('+',B('*',dl,r),B('*',l,dr));
   if(o==='/')return B('/',B('-',B('*',dl,r),B('*',l,dr)),B('^',r,num(2)));
   if(r[0]==='n')return B('*',B('*',r,B('^',l,['n',[r[1][0]-1,r[1][1]]])),dl);
   return B('*',a,B('+',B('*',dr,F1('log',l)),B('/',B('*',r,dl),l)));}
 }
}
function show(a,nm=['z'],p=0){
 const q=(x,r)=>show(x,nm,r);let s,pr=9;
 if(a[0]==='n'){const[r,i]=a[1],c=x=>String(+x.toFixed(6));return i===0?c(r):r===0?(i===1?'i':c(i)+'i'):`(${c(r)}+${c(i)}i)`}
 if(a[0]==='v')return nm[a[1]];
 if(a[0]==='f')return a[1]+'('+q(a[2],0)+')';
 if(a[0]==='u'){s='-'+q(a[1],3);pr=3}
 else{const o=a[1];pr=o==='^'?4:'+-'.includes(o)?1:2;s=q(a[2],o==='^'?5:pr)+o+q(a[3],o==='^'?4:pr+(o==='-'||o==='/'?1:0))}
 return pr<p?'('+s+')':s;
}
const graph4=(f,x,y)=>{const w=f([x,y]);return[x,y,w[0],w[1]]};
function mesh(F,f,D,N){
 const pt=(x,y)=>{const q=graph4(f,x,y);return q.every(Number.isFinite)&&q.every(v=>Math.abs(v)<1e3)?apply(F,q):null};
 const out=[];
 for(let i=0;i<=N;i++){const a=-D+2*D*i/N,r=[],c=[];for(let j=0;j<=N;j++){const b=-D+2*D*j/N;r.push(pt(a,b));c.push(pt(b,a))}out.push(r,c)}
 return out;
}
// g(t)=f(z1(t))-z2(t); local minima of |g| on a scan, refined by golden-section search
function intersect(F,P,f,R,tol=1e-7,N=4000,dup=1e-5){
 const g=t=>{const q=point(F,P,t);if(f.res)return f.res(q);const w=f([q[0],q[1]]);return Math.hypot(w[0]-q[2],w[1]-q[3])};
 const ts=[],ys=[];for(let i=0;i<=N;i++){const t=-R+2*R*i/N;ts.push(t);ys.push(g(t))}
 if(ys.filter(y=>y<tol).length>N/2)return{contained:true,roots:[],best:0};
 const roots=[];let best=Infinity,cnt=0;
 for(let i=0;i<=N&&cnt<60;i++){
  if(!(ys[i]<(i>0?ys[i-1]:Infinity)&&ys[i]<=(i<N?ys[i+1]:Infinity)))continue;
  cnt++;let a=ts[Math.max(i-1,0)],b=ts[Math.min(i+1,N)];
  for(let k=0;k<80;k++){const c=a+(b-a)*.382,d=a+(b-a)*.618;if(g(c)<g(d))b=d;else a=c}
  let t=(a+b)/2,e=g(t),slope=null;
  if(f.r&&f.dr){ // Gauss-Newton polish with exact derivatives: minimise |r+dr*delta| over real delta
   for(let k=0;k<40;k++){const q=point(F,P,t),r=f.r(q),d=f.dr(q),den=d[0]*d[0]+d[1]*d[1];if(!(den>1e-26))break;
    const t2=t-(d[0]*r[0]+d[1]*r[1])/den,e2=g(t2);if(!(e2<=e))break;const done=Math.abs(t2-t)<1e-15;t=t2;e=e2;if(done)break}
   const d=f.dr(point(F,P,t));slope=Math.hypot(d[0],d[1]);
  }
  best=Math.min(best,e);
  if(e<tol&&roots.every(r=>Math.abs(r.t-t)>dup))roots.push({t,err:e,slope});
 }
 return{contained:false,roots,best};
}
function test3(){
 const near=(a,b,e=1e-9)=>a.every((x,i)=>Math.abs(x-b[i])<e),A=make(null,'A'),f=parse('z^2');
 let bad=false;try{parse('foo(z)')}catch{try{parse('z+')}catch{bad=true}}
 const r1=intersect(A,[.3,.33,.24],f,4),r2=intersect(A,[0,.25,0],f,4),r3=intersect(A,[2,2,2],f,4);
 const ks=[[1,2,3,4],[0,1,-1,0],[1,0,0,0],[0,0,0,1],[2,-1,.5,3]];
 for(let i=1;i<=15;i++)ks.push([Math.sin(i),Math.cos(2*i),Math.sin(3*i+1),Math.cos(5*i)]);
 const found=ks.every(v=>{const F=make(v,'o'),q=graph4(f,.5,-.3),P=apply(F,q),t0=dot(q.map((x,i)=>x-base(F,P)[i]),F.n);return intersect(F,P,f,6).roots.some(r=>Math.abs(r.t-t0)<1e-5)});
 return[
 ['式パーサー: z²+2z, −z², 1/z, exp(iπ)',near(parse('z^2+2z')([1,2]),[-1,8])&&near(parse('-z^2')([1,2]),[3,-4])&&near(parse('1/z')([0,1]),[0,-1])&&near(parse('exp(i*pi)')([0,0]),[-1,0])],
 ['未対応の関数・不完全な式を拒否',bad],
 ['グラフの4次元座標 (1,2,−3,4)',near(graph4(f,1,2),[1,2,-3,4])],
 ['射影後の座標 (1,−1,4)',near(apply(A,[1,2,-3,4]),[1,-1,4])],
 ['交点: P=(.3,.33,.24) で t=√2·0.235 の1個',r1.roots.length===1&&Math.abs(r1.roots[0].t-Math.SQRT2*.235)<1e-6],
 ['特異像 P=(0,¼,0): 重根 s=½',r2.roots.length===1&&Math.abs(r2.roots[0].t-Math.SQRT2*.375)<1e-6],
 ['像の外の点は交点なし',r3.roots.length===0],
 ['任意の核で既知のグラフ点を交点として検出',found]];
}
const st=selfTest;
// ---- Phase 4: u+iv input, implicit g(z,w)=0, numerical Cauchy-Riemann check ----
const re=c=>Math.abs(c[1])<=1e-9*(1+Math.abs(c[0]))?c[0]:NaN;
const fuv=(pu,pv)=>z=>{const X=[z[0],0],Y=[z[1],0];return[re(pu(X,Y)),re(pv(X,Y))]};
const mk=g=>Object.assign(()=>[NaN,NaN],{res:q=>Math.hypot(...g([q[0],q[1]],[q[2],q[3]]))});
function crCheck(f,D,m=9){
 let max=-1,n=0,at=null;const h=1e-5;
 for(let i=0;i<m;i++)for(let j=0;j<m;j++){
  const x=-D+2*D*(i+.5)/m,y=-D+2*D*(j+.5)/m,px=f([x+h,y]),mx=f([x-h,y]),py=f([x,y+h]),my=f([x,y-h]);
  const ux=(px[0]-mx[0])/(2*h),vx=(px[1]-mx[1])/(2*h),uy=(py[0]-my[0])/(2*h),vy=(py[1]-my[1])/(2*h);
  const e=Math.max(Math.abs(ux-vy),Math.abs(uy+vx))/(1+Math.abs(ux)+Math.abs(uy)+Math.abs(vx)+Math.abs(vy));
  if(Number.isFinite(e)){n++;if(e>max){max=e;at=[x,y]}}
 }
 return{n,max:n?max:NaN,at};
}
// Newton on (Re,Im) of a complex residual in one free complex variable; numeric 2x2 Jacobian, several seeds
function roots(res,seeds){
 const out=[];
 for(const s of seeds){
  let x=s[0],y=s[1];
  for(let k=0;k<40;k++){
   const r=res(x,y),h=1e-6,a=res(x+h,y),b=res(x,y+h),j11=(a[0]-r[0])/h,j21=(a[1]-r[1])/h,j12=(b[0]-r[0])/h,j22=(b[1]-r[1])/h,d=j11*j22-j12*j21;
   if(!(Math.abs(d)>1e-14))break;
   const dx=(r[0]*j22-r[1]*j12)/d,dy=(j11*r[1]-j21*r[0])/d;x-=dx;y-=dy;
   if(Math.hypot(dx,dy)<1e-13)break;
  }
  const r=res(x,y);
  if(Math.hypot(r[0],r[1])<1e-9&&out.every(o=>Math.hypot(o[0]-x,o[1]-y)>1e-6))out.push([x,y]);
 }
 return out;
}
// solution set of g(z,w)=0 in R^4 from two charts: z fixed (solve w) and w fixed (solve z); not a proof of completeness
// complex Newton with an analytic derivative (quadratic convergence)
// section of the graph by the hyperplane x_k = s (k=0..3 for a,b,c,d): marching squares on (x,y), edge roots by bisection
function slice(f,k,s,D,N){
 const hq=(x,y)=>{const w=f([x,y]),q=[x,y,w[0],w[1]];return{h:q[k]-s,q}},X=i=>-D+2*D*i/N,H=[];
 for(let i=0;i<=N;i++){H.push([]);for(let j=0;j<=N;j++)H[i].push(hq(X(i),X(j)))}
 const edge=(x1,y1,h1,x2,y2)=>{let a=0,b=1;for(let it=0;it<50;it++){const t=(a+b)/2;if((hq(x1+t*(x2-x1),y1+t*(y2-y1)).h<0)===(h1<0))a=t;else b=t}const t=(a+b)/2;return hq(x1+t*(x2-x1),y1+t*(y2-y1)).q};
 const segs=[];
 for(let i=0;i<N;i++)for(let j=0;j<N;j++){
  const c=[[i,j],[i+1,j],[i+1,j+1],[i,j+1]],pts=[];
  for(let e=0;e<4;e++){const a=c[e],b=c[(e+1)%4],ha=H[a[0]][a[1]].h,hb=H[b[0]][b[1]].h;
   if(Number.isFinite(ha)&&Number.isFinite(hb)&&(ha<0)!==(hb<0))pts.push(edge(X(a[0]),X(a[1]),ha,X(b[0]),X(b[1])))}
  if(pts.length>=2&&pts.every(p=>p.every(Number.isFinite))){segs.push([pts[0],pts[1]]);if(pts.length===4)segs.push([pts[2],pts[3]])}
 }
 return segs;
}
function rootsC(res,dres,seeds){
 const out=[];
 for(const s of seeds){let z=s.slice();
  for(let k=0;k<60;k++){const d=div(res(z),dres(z));if(!d.every(Number.isFinite))break;z=[z[0]-d[0],z[1]-d[1]];if(Math.hypot(d[0],d[1])<1e-15)break}
  const r=res(z);
  if(Math.hypot(r[0],r[1])<1e-12&&out.every(o=>Math.hypot(o[0]-z[0],o[1]-z[1])>1e-6))out.push(z);
 }
 return out;
}
function sol(g,D,N,A){
 const gz=A&&compile(diff(A,0)),gw=A&&compile(diff(A,1));
 const seeds=[-1.5,0,1.5].flatMap(a=>[-1.5,0,1.5].map(b=>[a,b])),out=[];
 for(let i=0;i<=N;i++)for(let j=0;j<=N;j++){
  const x=-D+2*D*i/N,y=-D+2*D*j/N;
  for(const w of A?rootsC(u=>g([x,y],u),u=>gw([x,y],u),seeds):roots((a,b)=>g([x,y],[a,b]),seeds))out.push([x,y,w[0],w[1]]);
  for(const z of A?rootsC(u=>g(u,[x,y]),u=>gz(u,[x,y]),seeds):roots((a,b)=>g([a,b],[x,y]),seeds))out.push([z[0],z[1],x,y]);
 }
 return out.filter(q=>q.every(v=>Math.abs(v)<20));
}
function test4(){
 const near=(a,b,e=1e-9)=>a.every((x,i)=>Math.abs(x-b[i])<e),A=make(null,'A'),Z=['z','w'],XY=['x','y'];
 const fz=fuv(parse('x^2-y^2',XY),parse('2*x*y',XY)),fc=fuv(parse('x',XY),parse('-y',XY)),g1=parse('w^2-z',Z);
 const rt=roots((a,b)=>g1([4,0],[a,b]),[[0,0],[1,1],[-1,-1],[1,-1]]),S2=sol(g1,2,6);
 const rr=intersect(A,[.3,.33,.24],mk(parse('w-z^2',Z)),4);
 const ks=[[1,2,3,4],[0,1,-1,0],[1,0,0,0],[2,-1,.5,3]];
 for(let i=1;i<=15;i++)ks.push([Math.sin(i),Math.cos(2*i),Math.sin(3*i+1),Math.cos(5*i)]);
 const found=ks.every(v=>{const F=make(v,'o'),w=parse('sqrt(z)')([.5,-.3]),q=[.5,-.3,w[0],w[1]],P=apply(F,q),t0=dot(q.map((x,i)=>x-base(F,P)[i]),F.n);return intersect(F,P,mk(g1),6).roots.some(r=>Math.abs(r.t-t0)<1e-5)});
 return[
 ['2変数パーサー: z·w = (−5, 10)',near(parse('z*w',Z)([1,2],[3,4]),[-5,10])],
 ['u=x²−y², v=2xy は f(z)=z² に一致',near(fz([1,2]),[-3,4])],
 ['CR判定: z² は満たし、共役 z̄ は満たさない',crCheck(fz,2).max<1e-6&&crCheck(fc,2).max>.1],
 ['陰関数 w²=z (z=4) の根 w=±2',rt.length===2&&rt.every(r=>Math.abs(Math.abs(r[0])-2)<1e-9&&Math.abs(r[1])<1e-9)],
 ['解集合の全点で |g|<1e-8',S2.length>20&&S2.every(q=>Math.hypot(...g1([q[0],q[1]],[q[2],q[3]]))<1e-8)],
 ['陰関数 w−z²=0 は陽関数 z² と同じ交点',rr.roots.length===1&&Math.abs(rr.roots[0].t-Math.SQRT2*.235)<1e-6],
 ['任意の核で陰関数 w²=z の既知点を交点として検出',found]];
}
return{dot,n0,make,apply,base,point,polar,ast,compile,parse,diff,show,B,OP,slice,graph4,mesh,intersect,roots,sol,fuv,crCheck,implicit:mk,selfTest:()=>st().concat(test3(),test4())};
})();
if(typeof module!=='undefined'&&module.exports)module.exports=M;
