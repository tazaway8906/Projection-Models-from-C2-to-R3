const LS='complex-fiber-explorer:v1';
const $=i=>document.getElementById(i), f=x=>String(+x.toFixed(6)), vec=a=>'('+a.map(f).join(', ')+')';
const init=()=>({v:[0,1,-1,0],mode:'o',P:[1,.5,1],h:1,t:0,R:4,f:'z^2',D:2,N:24,tol:1e-7,m:'e',fu:'x^2-y^2',fv:'2*x*y',fg:'w^2-z'}), home=()=>({az:-1.1,el:.5,k:55,x:0,y:0});
let S=init(),V=home(),F,tab='Projection',fn,GR,IX,CL;
try{Object.assign(S,JSON.parse(localStorage.getItem(LS)));M.make(S.v,S.mode)}catch{S=init()}
const tabs={
 Projection:()=>`F(x) = Ax（行は射影先の基底）<pre>${F.B.map(r=>r.map(x=>f(x).padStart(11)).join('')).join('\n')}</pre>rank A = 3、${F.mode==='o'?'AAᵀ = I':'AAᵀ = diag(1,2,1)（正規直交ではありません）'}`,
 Kernel:()=>`単位化した n = ${vec(F.n)}<br>α = ${f(F.n[0])} + (${f(F.n[1])})i、β = ${f(F.n[2])} + (${f(F.n[3])})i<br>F(n) = ${vec(M.apply(F,F.n))}<br>n·n₀ = ${f(M.dot(F.n,M.n0))}　n₀ = (0,1,−1,0)/√2`,
 Fiber:()=>`F⁻¹(P) = { p₀ + t n : t ∈ ℝ }、p₀ = Aᵀ(AAᵀ)⁻¹P ⟂ n${F.mode==='A'?'<br>仕様の表示: (X, s, Y−s, Z)、s = Y/2 + t/√2':''}`,
 Function:()=>`Γ_f = { (z, f(z)) } ⊂ ℂ² ≅ ℝ⁴、(x, y, u, v) = (Re z, Im z, Re f, Im f)<br>${S.m==='r'?`u = ${S.fu}、v = ${S.fv}`:S.m==='i'?`g(z, w) = ${S.fg}`:`f(z) = ${S.f}`}${fn?'':'（式エラー）'}<br>交点条件: ${S.m==='i'?'g(z₁(t), z₂(t)) = 0':'g(t) = f(z₁(t)) − z₂(t) = 0'}、z₁ = a + ib、z₂ = c + id<br>探索: t∈[−${S.R}, ${S.R}] を4000点で走査し、|g| の極小を黄金分割法で精密化、|g| &lt; ${S.tol} を採用`,
 Differential:diffTab,Singularities:singTab,Curve:curveTab,Compare:cmpTab,
 Tests:()=>M.selfTest().map(([n,ok])=>(ok?'✓ 合格 ':'✗ 失敗 ')+n).join('<br>')
};
for(const n in tabs){const b=document.createElement('button');b.textContent=n;b.onclick=()=>{tab=n;update()};$('tabs').append(b,' ')}
const set=(id,x)=>{const e=$(id)||id;if(e!==document.activeElement)e.value=x};
function update(){
 $('err').textContent='';
 try{F=M.make(S.v,S.mode)}catch(e){$('err').textContent=e.message;return}
 if(S.mode==='o'&&Math.abs(M.dot(F.n,M.n0))<.05)$('err').textContent='注意: 基底の切替面 n·n₀=0 の近くです';
 set('pm',S.mode);
 document.querySelectorAll('[data-v]').forEach((e,i)=>{e.disabled=S.mode==='A';set(e,S.mode==='A'?[0,1,-1,0][i]:S.v[i])});
 [0,1,2].forEach(i=>set('p'+i,S.P?f(S.P[i]):i===2?S.h:''));
 S.t=Math.max(-S.R,Math.min(S.R,S.t));$('t').min=-S.R;$('t').max=S.R;set('t',S.t);set('tn',S.t);set('rg',S.R);
 set('fsrc',S.f);set('usrc',S.fu);set('vsrc',S.fv);set('gsrc',S.fg);set('fm',S.m);document.querySelectorAll('[data-m]').forEach(e=>e.hidden=e.dataset.m!==S.m);set('fdom',S.D);set('fres',S.N);set('ftol',S.tol);
 build();
 GR=fn&&S.m!=='i'&&$('gr').checked?M.mesh(F,fn,S.D,S.N):null;CL=fn&&S.m==='i'&&$('gr').checked?cloud():null;IX=fn&&S.P?M.intersect(F,S.P,fn,S.R,S.tol):null;SG=AS?M.singular(F,AS,S.D):null;
 info();$('tab').innerHTML=tabs[tab]();draw();
 try{localStorage.setItem(LS,JSON.stringify(S))}catch{}
}
let pg,SOL,SK,AS,SG;
function build(){
 $('ferr').textContent='';fn=null;AS=null;
 try{
  if(S.m==='r')fn=M.fuv(M.parse(S.fu,['x','y']),M.parse(S.fv,['x','y']));
  else if(S.m==='i'){pg=M.parse(S.fg,['z','w']);fn=M.implicit(pg)}
  else{AS=M.ast(S.f);fn=M.compile(AS)}
 }catch(x){$('ferr').textContent=x.message}
}
function cloud(){
 const k=S.fg+'|'+S.D+'|'+S.N;if(SK!==k){SK=k;SOL=M.sol(pg,S.D,Math.min(S.N,16))}
 return SOL.map(q=>M.apply(F,q));
}
function holo(){
 if(S.m==='e')return'<h2>正則性</h2><b>解析的判定（式の構造）:</b> 正則関数の合成です（分岐切断・極を除く）。';
 if(S.m==='i')return'<h2>正則性</h2>g の正則性判定は未実装です。解集合は実2次元の曲面として数値的に求めています（Newton 法、z₁ 固定と z₂ 固定の2方向）。';
 const c=M.crCheck(fn,S.D);
 if(!c.n)return'<h2>正則性</h2>サンプル点を評価できません。';
 const ok=c.max<1e-6;
 return`<h2>正則性（コーシー・リーマン）</h2><b>数値サンプリング:</b> ${c.n} 点で中心差分により u<sub>x</sub>=v<sub>y</sub>, u<sub>y</sub>=−v<sub>x</sub> を確認。最大相対残差 ${c.max.toExponential(2)}。<br><b>${ok?'サンプル点では CR を満たす（証明ではありません）':'CR を満たさない（非正則）。反例点 ('+f(c.at[0])+', '+f(c.at[1])+')'}</b><br><small>解析的判定（記号微分）は Phase 5 で実装予定です。</small>`;
}
function analysis(){
 if(!fn)return'<h2>Analysis</h2>f(z) の式エラーを修正してください';
 const R=IX.roots,L=R.map((r,i)=>{const q=M.point(F,S.P,r.t);return`<br><button data-t="${r.t}">#${i+1} t=${f(r.t)}</button> (a,b,c,d)=${vec(q)}<br>z₁=${f(q[0])}+${f(q[1])}i, z₂=${f(q[2])}+${f(q[3])}i<br>3D位置=${vec(S.P)}`}).join('');
 return`<h2>Analysis（${{e:'f = '+S.f,r:'u, v 入力',i:'g = '+S.fg}[S.m]}）</h2>${IX.contained?'<b>ファイバー全体がグラフ上にあります（交点は無限個）</b>':R.length?`<b>交点 ${R.length} 個</b>（t∈[−${S.R}, ${S.R}] の数値解）${L}`:`交点なし（残差の最小 ${IX.best.toExponential(2)}）`}<br><small>有限範囲の数値解です。未探索領域に解がないことは保証しません。P が像 F(Γ_f) 上にない一般の点では、交点なしが正常です。</small>${holo()}`;
}
function info(){
 if(!S.P){$('R').innerHTML='<h2>Selected Point</h2>3D画面をクリックして点を選択してください';return}
 const p0=M.base(F,S.P),q=M.point(F,S.P,S.t),z=[M.polar(q[0],q[1]),M.polar(q[2],q[3])];
 $('R').innerHTML=`<h2>Selected Point</h2>P = ${vec(S.P)}<br>F(q(t)) = ${vec(M.apply(F,q))}
<h2>Fiber Coordinate</h2>p₀ = ${vec(p0)}<br>n = ${vec(F.n)}<br>t = ${f(S.t)}${F.mode==='A'?'<br>s = b = '+f(q[1]):''}<br>(a,b,c,d) = ${vec(q)}
<h2>Complex Coordinates</h2><table><tr><th></th><th>z₁</th><th>z₂</th></tr>${[['Re','re'],['Im','im'],['絶対値','abs'],['偏角 rad','arg']].map(([l,k])=>`<tr><th>${l}</th>${z.map(c=>`<td>${c[k]===null?'未定義':f(c[k])}</td>`).join('')}</tr>`).join('')}</table>
${analysis()}<p><button id="cp">座標と式をコピー</button></p>`;
 $('R').querySelectorAll('[data-t]').forEach(b=>b.onclick=()=>{S.t=+b.dataset.t;update()});
 $('cp').onclick=e=>{const b=e.target,fail=()=>b.textContent='コピーできません';
  try{navigator.clipboard.writeText(`P=${vec(S.P)}\nq(t)=${vec(p0)}+t${vec(F.n)}\nt=${f(S.t)}\n(a,b,c,d)=${vec(q)}\nz1=${f(q[0])}+(${f(q[1])})i\nz2=${f(q[2])}+(${f(q[3])})i`).then(()=>b.textContent='コピーしました',fail)}catch{fail()}};
}
function fit(c){const d=devicePixelRatio||1,w=c.clientWidth,h=c.clientHeight;c.width=w*d;c.height=h*d;const g=c.getContext('2d');g.scale(d,d);g.font='12px system-ui';return[g,w,h]}
// orthographic camera: right r, up u, toward viewer n
const cam=()=>{const{az,el}=V,c=Math.cos(el),s=Math.sin(el),x=Math.cos(az),y=Math.sin(az);return{r:[-y,x,0],u:[-s*x,-s*y,c],n:[c*x,c*y,s]}};
function draw(){
 if(!F)return;
 let[g,w,h]=fit($('cv'));const{r,u}=cam(),sc=p=>[w/2+V.x+V.k*M.dot(p,r),h/2+V.y-V.k*M.dot(p,u)];
 const line=(a,b,c,d=[])=>{g.strokeStyle=c;g.setLineDash(d);g.beginPath();g.moveTo(...sc(a));g.lineTo(...sc(b));g.stroke()};
 const text=(t,p,c)=>{g.fillStyle=c;const[x,y]=sc(p);g.fillText(t,x+6,y-6)};
 if($('grid').checked)for(let i=-4;i<=4;i++){line([i,-4,0],[i,4,0],'#2b3d58');line([-4,i,0],[4,i,0],'#2b3d58')}
 if($('axes').checked)['X','Y','Z'].forEach((n,i)=>{const e=[0,0,0];e[i]=4;line([0,0,0],e,'#E8EEF7');text(n,e,'#E8EEF7')});
 if($('img').checked)['a','b','c','d'].forEach((n,j)=>{const e=F.B.map(row=>row[j]*2);line([0,0,0],e,'#58A6FF',[5,4]);text('2F(e_'+n+')',e,'#58A6FF')});
 if(SG)for(const s of SG.pts){const[x,y]=sc(s.P);g.setLineDash([]);g.strokeStyle=g.fillStyle='#FF6B83';g.lineWidth=2;g.strokeRect(x-6,y-6,12,12);g.fillText('特異像',x+9,y+4);g.lineWidth=1}
 if(CL){g.fillStyle='rgba(84,184,240,.7)';for(const p of CL){const[x,y]=sc(p);g.fillRect(x-1,y-1,2.5,2.5)}}
 if(GR){g.setLineDash([]);g.strokeStyle='rgba(84,184,240,.5)';for(const ln of GR){g.beginPath();let pen=false;for(const p of ln){if(!p){pen=false;continue}const[x,y]=sc(p);pen?g.lineTo(x,y):g.moveTo(x,y);pen=true}g.stroke()}}
 if(S.P){const P=S.P;line(P,[P[0],P[1],0],'#9DAEC3',[2,3]);g.fillStyle='#FFC857';g.beginPath();g.arc(...sc(P),6,0,7);g.fill();text('P '+vec(P),P,'#FFC857');if(IX&&(IX.roots.length||IX.contained)){g.setLineDash([]);g.strokeStyle='#55C99A';g.lineWidth=2;g.beginPath();g.arc(...sc(P),11,0,7);g.stroke()}}
 [g,w,h]=fit($('fc'));if(!S.P){drawCurve();return}
 const R=S.R,ends=[-R,R].map(t=>M.point(F,S.P,t)),q=M.point(F,S.P,S.t),m=Math.max(1,...ends.flat().map(Math.abs));
 const X=t=>(t+R)/(2*R)*w,Y=v=>h/2-v/m*(h/2-18),col=['#58A6FF','#55C99A','#FF6B83','#E8EEF7'],dash=[[],[8,4],[2,3],[10,3,2,3]];
 g.strokeStyle='#33445B';g.beginPath();g.moveTo(0,h/2);g.lineTo(w,h/2);g.stroke();
 col.forEach((c,i)=>{g.strokeStyle=g.fillStyle=c;g.setLineDash(dash[i]);g.beginPath();g.moveTo(X(-R),Y(ends[0][i]));g.lineTo(X(R),Y(ends[1][i]));g.stroke();
  g.beginPath();g.moveTo(i*90+4,8);g.lineTo(i*90+28,8);g.stroke();g.fillText('abcd'[i]+'='+(+q[i].toFixed(3)),i*90+32,12);g.beginPath();g.arc(X(S.t),Y(q[i]),3,0,7);g.fill()});
 if(IX)IX.roots.forEach(r=>{g.setLineDash([4,3]);g.lineWidth=1;g.strokeStyle='#55C99A';g.beginPath();g.moveTo(X(r.t),18);g.lineTo(X(r.t),h);g.stroke()});
 g.setLineDash([]);g.strokeStyle='#F0B44D';g.lineWidth=2;g.beginPath();g.moveTo(X(S.t),18);g.lineTo(X(S.t),h);g.stroke();drawCurve();
}
document.querySelectorAll('[data-v]').forEach(e=>e.oninput=()=>{S.v[e.dataset.v]=parseFloat(e.value);update()});
[0,1,2].forEach(i=>$('p'+i).oninput=e=>{const x=parseFloat(e.target.value);if(!Number.isFinite(x))return;S.P=S.P||[0,0,S.h];S.P[i]=x;if(i===2)S.h=x;update()});
$('pm').onchange=e=>{S.mode=e.target.value;update()};
for(const id of['t','tn'])$(id).oninput=e=>{const x=parseFloat(e.target.value);if(!Number.isFinite(x))return;S.R=Math.max(S.R,Math.abs(x));S.t=x;update()};
$('rg').onchange=e=>{const x=parseFloat(e.target.value);if(x>0)S.R=x;update()};
for(const id of['axes','grid','img','gr'])$(id).onchange=update;
$('fsrc').oninput=e=>{S.f=e.target.value;update()};
$('usrc').oninput=e=>{S.fu=e.target.value;update()};
$('vsrc').oninput=e=>{S.fv=e.target.value;update()};
$('gsrc').oninput=e=>{S.fg=e.target.value;update()};
$('fm').onchange=e=>{S.m=e.target.value;update()};
$('fdom').onchange=e=>{const x=+e.target.value;if(x>0)S.D=x;update()};
$('fres').onchange=e=>{const x=Math.round(+e.target.value);if(x>=4&&x<=80)S.N=x;update()};
$('ftol').onchange=e=>{const x=+e.target.value;if(x>0)S.tol=x;update()};
$('gp').onclick=()=>{if(!fn)return;const x=+$('gx').value,y=+$('gy').value,w=S.m==='i'?M.roots((a,b)=>pg([x,y],[a,b]),[[0,0],[1,1],[-1,-1],[1,-1],[-1,1]])[0]:null;if(S.m==='i'&&!w){$('ferr').textContent='この z₁ では解が見つかりません';return}const q=w?[x,y,w[0],w[1]]:M.graph4(fn,x,y),P=M.apply(F,q);if(!P.every(Number.isFinite))return;const p0=M.base(F,P);S.P=P;S.h=P[2];S.t=M.dot(q.map((v,i)=>v-p0[i]),F.n);S.R=Math.max(S.R,Math.abs(S.t));update()};
$('vr').onclick=()=>{V=home();draw()};
$('clr').onclick=()=>{S.P=null;update()};
$('rst').onclick=()=>{S=init();V=home();update()};
const cv=$('cv');let drag=null;
cv.onpointerdown=e=>{drag={x:e.clientX,y:e.clientY,m:0,pan:e.button===2||e.shiftKey};cv.setPointerCapture(e.pointerId)};
cv.onpointermove=e=>{if(!drag)return;const dx=e.clientX-drag.x,dy=e.clientY-drag.y;drag.m+=Math.abs(dx)+Math.abs(dy);drag.x=e.clientX;drag.y=e.clientY;
 if(drag.pan){V.x+=dx;V.y+=dy}else{V.az-=dx*.01;V.el=Math.max(-1.5,Math.min(1.5,V.el+dy*.01))}draw()};
cv.onpointerup=e=>{if(drag&&drag.m<5&&e.button===0)pick(e);drag=null};
cv.onpointercancel=()=>drag=null;
cv.oncontextmenu=e=>e.preventDefault();
cv.onwheel=e=>{e.preventDefault();V.k=Math.max(8,Math.min(500,V.k*Math.exp(-e.deltaY*.001)));draw()};
// a click is a ray; intersect it with the working plane Z = h
function pick(e){
 const b=cv.getBoundingClientRect(),{r,u,n}=cam(),a=(e.clientX-b.left-b.width/2-V.x)/V.k,c=-(e.clientY-b.top-b.height/2-V.y)/V.k;
 if(Math.abs(n[2])<.05){$('err').textContent='作業平面を真横から見ているため選択できません。視点を回転してください';return}
 const l=(S.h-c*u[2])/n[2];
 S.P=[0,1].map(i=>+(a*r[i]+c*u[i]+l*n[i]).toFixed(3)).concat(S.h);update();
}
const fc=$('fc'),pickT=e=>{const b=fc.getBoundingClientRect();S.t=+Math.max(-S.R,Math.min(S.R,(e.clientX-b.left)/b.width*2*S.R-S.R)).toFixed(3);update()};
fc.onpointerdown=e=>{fc.setPointerCapture(e.pointerId);pickT(e)};
fc.onpointermove=e=>{if(e.buttons)pickT(e)};
new ResizeObserver(()=>draw()).observe($('cv'));
update();

function diffTab(){
 if(!AS)return'陽関数モード（正則関数）で利用できます';
 const D1=M.diff(AS,0),n=F.n,al=[n[0],n[1]],be=[n[2],n[3]],d=M.compile(D1);
 let s=`f′(z) = ${M.show(D1)}、f″(z) = ${M.show(M.diff(D1,0))}（記号微分: 解析的）<br>接空間 T = {(h, f′(z)h) : h∈ℂ}。実核方向 n=(α,β) が T に含まれる ⟺ β = f′(z)α（α≠0 なら f′(z)=β/α）<br>α = ${f(al[0])}+${f(al[1])}i、β = ${f(be[0])}+${f(be[1])}i`;
 if(Math.hypot(...al)<1e-12)return s+'<br>α=0: n は T に含まれないため F|Γ は至る所はめ込みです（特異点なし）。';
 const c=M.OP['/'](be,al);s+=`、β/α = ${f(c[0])}+${f(c[1])}i`;
 if(S.P){const q=M.point(F,S.P,S.t),z=[q[0],q[1]],v=d(z),r=M.OP['*'](v,al);
  s+=`<br>選択点 z₁ = ${f(z[0])}+${f(z[1])}i: f′(z₁) = ${f(v[0])}+${f(v[1])}i、|f′(z₁)α−β| = ${Math.hypot(r[0]-be[0],r[1]-be[1]).toExponential(2)}、階数指標 sinθ = ${M.rankInd(F,d,z).toExponential(2)}（0 ⇔ 階数低下）`}
 return s;
}
function singTab(){
 if(!AS||!SG)return'陽関数モード（正則関数）で利用できます';
 if(SG.noAlpha)return'α=0（核が z₂ 方向のみ）: 特異点はありません。';
 const rows=SG.pts.map((p,i)=>`<tr><td>#${i+1}</td><td>${f(p.z[0])}+${f(p.z[1])}i</td><td>${vec(p.P)}</td><td>${f(p.t)}</td><td>${p.res.toExponential(1)}</td><td>${p.rank.toExponential(1)}</td><td>${f(p.fpp[0])}+${f(p.fpp[1])}i</td><td>${Math.abs(p.det)>1e-6?'cross-cap（2-jet条件）':'f″=0: 高次の退化（未分類）'}</td><td><button data-sg="${i}">P に設定</button></td></tr>`).join('');
 return`存在条件: f′(z) = β/α = ${f(SG.c[0])}+${f(SG.c[1])}i。定義域 |Re z|,|Im z| ≤ ${S.D} 内を Newton 法で探索: ${SG.pts.length} 個<table><tr><th></th><th>z*</th><th>射影像 P*</th><th>t*</th><th>|f′α−β|</th><th>sinθ</th><th>f″(z*)</th><th>型の候補</th><th></th></tr>${rows}</table><small>位置は数値解です。未探索の特異点が残る可能性があります。型は f″≠0 と 2-jet 条件 det[F(0,ω), F(0,iω), F(i·n)] ≠ 0（ω=f″α²）の数値評価に基づく候補で、存在条件（解析的）とは区別してください。</small>`;
}
function curveTab(){
 if(!AS)return'陽関数モード（正則関数）で利用できます';
 return`右下の図は、P のファイバー q(t)=p₀+tn に沿った C(t) = f(z₁(t)) − tβ（z₁(t)=z₁⁰+tα）を w′平面に描いたものです。交点 ⟺ C(t) = z₂⁰（金色の菱形）。C′(t) = f′(z₁(t))α − β なので、C′(t)=0 ⟺ f′(z₁(t)) = β/α（特異点の条件）。<br>基本射影 n∝(0,1,−1,0) では α=i/√2, β=−1/√2 となり、仕様の C_{f,X}(s)=f(X+is)+s、f′=i とパラメータの平行移動を除いて一致します。一般の核では、実際の n=(α,β) から再導出したこの式を使います。`;
}
function cmpTab(){
 if(!AS||!S.P)return'陽関数モードで P を選択してください';
 const q=M.point(F,S.P,S.t),vs=[F.n,[0,1,-1,0],[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1],[1,0,0,1]],rows=M.compare(AS,[q[0],q[1]],vs,S.R,S.D);
 return`選択点の z₁ に対するグラフ上の点 (z₁, f(z₁)) を、核ごとの直交射影で比較します（1行目が現在の核）。<table><tr><th>核 v</th><th>特異点数</th><th>その点のファイバーとグラフの交点数</th></tr>${rows.map(r=>`<tr><td>${vec(r.v)}</td><td>${r.sing}</td><td>${r.hits}</td></tr>`).join('')}</table>`;
}
function drawCurve(){
 const[g,w,h]=fit($('cc'));g.fillStyle='#9DAEC3';g.fillText('C(t) = f(z₁(t)) − tβ（w′平面）',6,13);
 if(!AS||!S.P){g.fillText(AS?'P を選択してください':'陽関数モードのみ',6,30);return}
 const n=F.n,p0=M.base(F,S.P),R=S.R,T=[p0[2],p0[3]],C=t=>{const y=fn([p0[0]+t*n[0],p0[1]+t*n[1]]);return[y[0]-t*n[2],y[1]-t*n[3]]},pts=[];
 for(let i=0;i<=300;i++)pts.push(C(-R+2*R*i/300));
 const ok=pts.filter(p=>p.every(v=>Number.isFinite(v)&&Math.abs(v)<1e3)),xs=ok.map(p=>p[0]).concat(T[0]),ys=ok.map(p=>p[1]).concat(T[1]);
 const x0=Math.min(...xs),y0=Math.min(...ys),k=Math.min((w-24)/(Math.max(...xs)-x0||1),(h-44)/(Math.max(...ys)-y0||1)),X=a=>12+(a-x0)*k,Y=b=>h-18-(b-y0)*k;
 g.strokeStyle='#54B8F0';g.beginPath();let pen=false;
 for(const p of pts){if(!ok.includes(p)){pen=false;continue}pen?g.lineTo(X(p[0]),Y(p[1])):g.moveTo(X(p[0]),Y(p[1]));pen=true}g.stroke();
 const[tx,ty]=[X(T[0]),Y(T[1])];g.fillStyle='#FFC857';g.beginPath();g.moveTo(tx,ty-6);g.lineTo(tx+6,ty);g.lineTo(tx,ty+6);g.lineTo(tx-6,ty);g.fill();g.fillText('z₂⁰',tx+8,ty-6);
 const c=C(S.t);if(c.every(Number.isFinite)){g.strokeStyle='#FFC857';g.beginPath();g.arc(X(c[0]),Y(c[1]),4,0,7);g.stroke()}
 if(IX)for(const r of IX.roots){const e=C(r.t);g.strokeStyle='#55C99A';g.lineWidth=2;g.beginPath();g.moveTo(X(e[0])-5,Y(e[1])-5);g.lineTo(X(e[0])+5,Y(e[1])+5);g.moveTo(X(e[0])+5,Y(e[1])-5);g.lineTo(X(e[0])-5,Y(e[1])+5);g.stroke();g.lineWidth=1}
 const z=[p0[0]+S.t*n[0],p0[1]+S.t*n[1]],r=M.OP['*'](M.compile(M.diff(AS,0))(z),[n[0],n[1]]);
 g.fillStyle='#9DAEC3';g.fillText('|C′(t)| = '+Math.hypot(r[0]-n[2],r[1]-n[3]).toExponential(1),6,h-4);
}
$('tab').onclick=e=>{const i=e.target.dataset&&e.target.dataset.sg;if(i===undefined||!SG)return;const p=SG.pts[+i];S.P=p.P.slice();S.h=p.P[2];S.t=p.t;S.R=Math.max(S.R,Math.abs(p.t));update()};
