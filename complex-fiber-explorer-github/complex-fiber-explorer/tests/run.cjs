const M=require('../src/math.js');require('../src/analysis.js');
let bad=0;for(const[n,ok]of M.selfTest()){console.log(ok?'PASS':'FAIL',n);if(!ok)bad++}
console.log(bad?bad+' failed':'all passed');process.exit(bad?1:0);
