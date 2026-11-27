// node plot.test.mjs: tick and number formatting checks for plot.js (run by tests/test_web.py).
import assert from 'node:assert/strict';
globalThis.document = undefined;
const { niceTicks, fmt } = await import('./plot.js');
assert.deepEqual(niceTicks(0, 10, 5), [0, 2, 4, 6, 8, 10]);
assert.deepEqual(niceTicks(0.1, 0.9, 4), [0.2, 0.4, 0.6, 0.8]);
assert.equal(fmt(123456), '1.2e+5');
assert.equal(fmt(0.5), '0.5');
console.log('plot ok');
