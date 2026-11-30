// node check.js — runs the full sequence headless and checks the physics lands where theory says.
const fs = require('fs'), vm = require('vm');
vm.runInThisContext(fs.readFileSync(__dirname + '/sim.js', 'utf8'));
const { C } = Sim, sim = new Sim(), uK = (T) => (T * 1e6).toFixed(2) + ' µK';
const log = (tag) => { const s = sim.stats(); console.log(tag.padEnd(12), 't=' + sim.t.toFixed(4) + 's', 'T=' + uK(s.T), 'N=' + s.N.toExponential(2), 'PSD=' + s.psd.toExponential(2), 'γ=' + sim.gamma.toFixed(0) + '/s', 'ν=' + (sim.rf() / 1e6).toFixed(3) + 'MHz'); return s; };

const res = {}, setStage = sim.setStage;
sim.setStage = function (st) { res[this.stage] = log('end ' + this.stage); console.log('   σ=' + res[this.stage].sig.map((v) => (v * 1e6).toFixed(0)).join('/') + ' µm'); setStage.call(this, st); };
let k = 0;
while (!sim.advance(0.01, 1e9, true)) if (sim.stage === 'evap' && ++k % 50 === 0) log('  evap');
res.final = log('final');

const Tth = Sim.TDoppler(-0.5, 0.1);
console.log('Doppler theory at Δ=-Γ/2, s=0.1:', uK(Tth));
const ok = (c, msg) => { if (!c) { console.error('FAIL:', msg); process.exitCode = 1; } };
ok(Math.abs(res.cool.T / Tth - 1) < 0.35, 'MOT should reach the Doppler temperature');
ok(res.final.T < 2e-6, 'evaporation should reach < 2 µK');
ok(res.final.psd > 1e3 * res.trap.psd, 'evaporation should raise PSD by > 1000x');
if (!process.exitCode) console.log('ok');
