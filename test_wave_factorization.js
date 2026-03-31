/**
 * اختبار فرضية التداخل الموجي لتحليل الأعداد المركبة
 * شبكة المرايا — H. Chaouchi 2026
 */

const R_CLASSES = [1, 7, 11, 13, 17, 19, 23, 29];
const TAU = {1:-0.183279,7:-0.033375,11:-0.090890,13:-0.108359,17:-0.135936,19:-0.162551,23:-0.151684,29:-0.167224};
const ZEROS = [14.134725,21.022040,25.010858,30.424876,32.935062,37.586178,40.918719,43.327073,48.005151,49.773832];

function isPrime(n){if(n<2)return false;if(n===2)return true;if(n%2===0)return false;for(let i=3;i*i<=n;i+=2)if(n%i===0)return false;return true;}
function factorize(n){const f=[];let d=2,m=n;while(d*d<=m){while(m%d===0){f.push(d);m=Math.floor(m/d);}d++;}if(m>1)f.push(m);return f;}

// حساب TAU ديناميكياً
function computeTAU(N) {
  const S = {};
  R_CLASSES.forEach(r => S[r] = 0);
  for(let p=7; p<=N; p++) {
    if(isPrime(p)) { const r=p%30; if(S[r]!==undefined) S[r]+=1/p; }
  }
  const lnlnN = Math.log(Math.log(N));
  const M = 0.2615;
  const tau = {};
  R_CLASSES.forEach(r => { tau[r] = S[r] - lnlnN/8 - M/8; });
  return tau;
}

// موجة A_r عند نقطة t
function A_r(r, t, tau, primesByR) {
  const tv = tau[r] || 0;
  let re=0, im=0;
  (primesByR[r]||[]).forEach(p => {
    const w = 1/Math.sqrt(p);
    const ph = (t + tv) * Math.log(p);
    re += w*Math.cos(ph); im -= w*Math.sin(ph);
  });
  return {re, im, mag:Math.sqrt(re*re+im*im), arg:Math.atan2(im,re)};
}

// تداخل موجي (تشابه كوسين)
function cosineSim(a, b) {
  const dot=a.reduce((acc,v,i)=>acc+v*b[i],0);
  const na=Math.sqrt(a.reduce((s,v)=>s+v*v,0));
  const nb=Math.sqrt(b.reduce((s,v)=>s+v*v,0));
  return dot/(na*nb);
}

function getWaves(n, tau) {
  const r=n%30, tauR=tau[r]||0, ln_n=Math.log(n);
  return R_CLASSES.map(rc=>Math.cos((tau[rc]+tauR)*ln_n));
}

// الاختبار الرئيسي
function runTests() {
  console.log('=== اختبار 1: التداخل الموجي ===');
  const composites = [77,91,143,209,253,299,361,391,481,529];
  let hits = 0;
  composites.forEach(n => {
    const f=factorize(n); if(f.length<2) return;
    const p=f[0], q=f[f.length-1];
    const wn=getWaves(n,TAU), wp=getWaves(p,TAU), wq=getWaves(q,TAU);
    const inter=wp.map((v,i)=>v+wq[i]);
    const sim=cosineSim(wn,inter);
    if(Math.abs(sim)>0.8) hits++;
    console.log(n+'('+p+'×'+q+'): sim='+sim.toFixed(4)+(Math.abs(sim)>0.8?' ✓':' ✗'));
  });
  console.log('النتيجة: '+hits+'/'+composites.length+'\n');

  console.log('=== اختبار 2: e^{γ_n} مقابل الأوليات ===');
  ZEROS.forEach((g,i) => {
    const eg=Math.exp(g);
    const round=Math.round(eg);
    const dist=Math.abs(eg-round);
    console.log('γ'+(i+1)+'='+g.toFixed(3)+' | e^γ≈'+round+' | مسافة='+dist.toFixed(4)+'| أولي='+isPrime(round));
  });

  console.log('\n=== اختبار 3: ln(n)≈γ_1 ===');
  const n=1376087, f=factorize(n);
  console.log('n='+n+'('+f.join('×')+') | ln(n)='+Math.log(n).toFixed(6)+' | γ_1='+ZEROS[0]);
}

runTests();
