// Run directly with Node 22 or later. This loads the shipped Wasm binary.
import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { readFileSync } from 'node:fs';
import createPrism from '../../Factor/prism.js';
import {
  parse, encode, product, describe, families, limits, validDegree, fitDegree,
} from '../../Factor/polynomial.js';

const quartic = ['4', '0', '5', '0', '1'];
for (const text of [
  'x^4 + 5x^2 + 4', 'X⁴ + 5·X² + 4', 'x**4 + 5*x**2 + 4',
  'ｘ＾４ ＋ ５ｘ＾２ ＋ ４', '0:4, 2:7, 2:-2, 4:1', '[[4,1],[2,5],[0,4]]',
  '+4 + x^5 - x^5 + 5x^2 + x^4', 'x^4 + x^2 + 4x^2 + 4x^0',
]) assert.deepEqual(parse(text, 'sparse'), quartic, text);
assert.deepEqual(parse('4,0,5,0,1,0', 'dense'), quartic);
assert.deepEqual(parse('[+1, 000, 5, -0, 4]', 'dense', true), quartic);
assert.deepEqual(parse('4 0\n5 0; 1', 'dense'), quartic);
assert.deepEqual(parse('[[0,9007199254740993], [0,-2]]', 'sparse'), ['9007199254740991']);
assert.deepEqual(describe(quartic), { degree: 4, height: 4, nonzero: 3 });
for (const [v, h] of [['1', 1], ['-2', 2], ['4', 3], ['9007199254740993', 55]]) {
  assert.equal(describe([v]).height, h);
}
for (const text of ['', '0', 'x - x', 'x^-1', 'x^2.5', '2/3*x', '1 2', '2xx',
  'x++3', 'x^4097', '[[1,3],]', '1:2,', '-1:4', 'foo()', '2x+<b>',
  'x' + ' '.repeat(50000) + '!', '8'.repeat(limits.digits + 1), 'x+'.repeat(limits.terms) + '1',
]) assert.throws(() => parse(text, 'sparse'), RangeError, text.slice(0, 24));
for (const text of ['1,,2', '1 2,', '[0,0]', '1e12', '1.2', '1/3', '0 '.repeat(4097) + '1']) {
  assert.throws(() => parse(text, 'dense'), RangeError, text);
}
assert.throws(() => parse(' '.repeat(limits.input + 1), 'dense'), /size/);

const byKey = key => families.find(f => f.key === key);
for (const [key, given, expected] of [
  ['sd', 1, 2], ['sd', 6, 8], ['sd', 9, 8], ['sd', 12, 16], ['sd', 200, 256],
  ['sd', 4096, 256], ['repeated', 3, 12], ['repeated', 13, 18], ['repeated', 4096, 4092],
  ['quad', 17, 18], ['quad', 520, 512], ['linear', 431, 192], ['eisen', 0, 1],
  ['dense', 7.1, 8], ['few', 1, 6], ['eisen', 7, 7],
]) assert.equal(fitDegree(byKey(key), given), expected);
for (const family of families) {
  assert.equal(fitDegree(family, NaN), null);
  let prev = 0;
  for (let d = -1; d <= limits.degree + 1; ++d) {
    const adjusted = fitDegree(family, d);
    assert.ok(validDegree(family, adjusted));
    assert.ok(adjusted >= prev);
    assert.equal(fitDegree(family, adjusted), adjusted);
    if (validDegree(family, d)) assert.equal(adjusted, d);
    prev = adjusted;
  }
}

const api = await createPrism({
  instantiateWasm(imports, receive) {
    const bytes = readFileSync(new URL('../../Factor/prism.wasm', import.meta.url));
    const module = new WebAssembly.Module(bytes);
    const instance = new WebAssembly.Instance(module, imports);
    receive(instance, module);
    return instance.exports;
  },
});
const decoder = new TextDecoder();
assert.equal(api._prism_input_capacity(), limits.input);
function output(n) {
  const i = Number(api._prism_output());
  return JSON.parse(decoder.decode(api.HEAPU8.subarray(i, i + n)));
}
function run(text, seed = 1234) {
  const bytes = new TextEncoder().encode(text);
  assert.ok(bytes.length <= limits.input);
  api.HEAPU8.set(bytes, Number(api._prism_input()));
  return output(api._prism_run(bytes.length, seed, 1));
}
const sample = (index, degree, seed, count = 1) => output(api._prism_sample(index, degree, seed, count));

// An independent product check over Z, without FLINT or the UI formatter.
function multiply(a, b) {
  const c = Array(a.length + b.length - 1).fill(0n);
  for (let i = 0; i < a.length; ++i) if (a[i]) {
    for (let j = 0; j < b.length; ++j) c[i + j] += a[i] * b[j];
  }
  return c;
}
function check(c, seed) {
  const result = run(c.join('\n'), seed);
  assert.equal(result.error, undefined, result.error);
  let out = [BigInt(result.content)];
  for (const { coefficients, multiplicity } of result.factors) {
    assert.ok(coefficients.length > 1 && BigInt(coefficients.at(-1)) > 0n);
    assert.ok(Number.isInteger(multiplicity) && multiplicity > 0);
    const factor = coefficients.map(BigInt);
    for (let i = 0; i < multiplicity; ++i) out = multiply(out, factor);
  }
  assert.deepEqual(out.map(String), c);
  return result;
}

assert.equal(run('0').error, 'zero');
for (const bad of ['', '\n1', '3\n', 'x', '--3', '1\n\n2', '1\0x', '8'.repeat(8193)]) {
  assert.equal(run(bad).error, 'invalid');
}
assert.equal(output(api._prism_run(limits.input + 1, 0, 1)).error, 'invalid');
assert.equal(output(api._prism_run(1, 0, 2)).error, 'threads');
assert.equal(output(api._prism_run(1, 0, 0)).error, 'threads');
assert.equal(check(quartic).threads, 1);
assert.ok(api._prism_factor_ms() >= 0);
assert.equal(product(check(['-90071992547409931235'])), '-90071992547409931235');
assert.equal(product(check(['1'])), '1');
assert.equal(product(check(parse('x^4096', 'sparse'))), 'x^4096');
assert.equal(check(quartic).factors.length, 2);
const projected = check(parse('x^6 + 1', 'sparse'), 2134);
assert.ok(projected.trials > 0);
assert.equal(projected.factors.length, 2);
const repeated = check(parse('-6x^6 + 12x^5 - 12x^4 + 12x^3 - 6x^2', 'sparse'));
assert.equal(repeated.content, '-6');
assert.deepEqual(repeated.factors.map(f => f.multiplicity).sort(), [1, 2, 2]);
assert.equal(check(parse('x^4 + 9007199254740994x^2 + 9007199254740993', 'sparse')).factors.length, 2);
assert.equal(check(parse('6x^2 + 7x + 2', 'sparse')).factors.length, 2);
assert.equal(check(parse('x^7 - 2', 'sparse')).factors.length, 1);

for (const [index, family] of families.entries()) {
  const max = fitDegree(family, limits.degree);
  const degree = fitDegree(family, 24);
  assert.equal(sample(index, family.min - 1, 1).error, 'degree');
  assert.equal(sample(index, max + 1, 1).error, 'degree');
  if (family.step || family.powers) assert.equal(sample(index, family.min + 1, 1).error, 'degree');
  for (const d of [family.min, max]) {
    const draw = sample(index, d, 2);
    assert.equal(draw.error, undefined, family.key);
    assert.equal(draw.coefficients.length, d + 1);
    assert.ok(draw.coefficients.join('\n').length <= limits.input, family.key);
  }
  for (const seed of [0, 1234, 4294967295]) {
    const c = sample(index, degree, seed).coefficients;
    assert.deepEqual(sample(index, degree, seed).coefficients, c);
    for (const [mode, order] of [['sparse', false], ['dense', false], ['dense', true]]) {
      assert.deepEqual(parse(encode(c, mode, order), mode, order), c);
    }
    const { content, factors } = check(c, seed);
    if (['sd', 'eisen'].includes(family.key)) assert.equal(factors.length, 1);
    if (family.key === 'repeated') assert.equal(content, '-45');
    if (family.key === 'linear') assert.equal(factors.length, degree);
    if (family.key === 'quad') assert.ok(factors.every(f => f.coefficients.length === 3));
    if (family.key === 'few') assert.equal(describe(c).nonzero, 3);
    if (family.key === 'binary') assert.ok(c.every(a => a === '1' || a === '-1'));
  }
}
assert.equal(sample(families.length, 4, 1).error, 'family');

const eisen = families.findIndex(f => f.key === 'eisen');
for (const count of [0, 7, 4294967295]) assert.equal(sample(eisen, 6, 0, count).error, 'factorCount');
assert.equal(sample(eisen, 4096, 0, 4096).error, 'sampleSize');
assert.notDeepEqual(sample(eisen, 128, 1, 128), sample(eisen, 128, 2, 128));

function checkEisenstein(d, count, seed, c = sample(eisen, d, seed, count).coefficients) {
  assert.equal(c.length, d + 1);
  assert.deepEqual(sample(eisen, d, seed, count).coefficients, c);
  const { factors, content } = check(c, seed);
  assert.equal(content, '1');
  assert.equal(factors.length, count);
  assert.equal(new Set(factors.map(f => f.coefficients.join(','))).size, count);
  for (const { coefficients: a, multiplicity } of factors) {
    assert.equal(multiplicity, 1);
    assert.equal(a.at(-1), '1');
    assert.ok(a.slice(0, -1).every(x => BigInt(x) % 2n === 0n));
    assert.equal(BigInt(a[0]) & 3n, 2n);
  }
  const degrees = factors.map(f => f.coefficients.length - 1).sort((a, b) => a - b);
  assert.equal(degrees.reduce((a, b) => a + b), d);
  if (1 < count && count < d) assert.ok(degrees[0] < degrees.at(-1));
  return degrees;
}
for (let d = 1; d <= 12; ++d) {
  for (let count = 1; count <= d; ++count) checkEisenstein(d, count, 0);
}
const splits = new Set();
for (const seed of [0, 1, 2, 3, 42, 1234, 4294967295]) {
  splits.add(checkEisenstein(24, 5, seed).join(','));
}
assert.ok(splits.size > 1);
checkEisenstein(128, 128, 1234);
// The expanded product exercises inputs above 256 KiB.
const largeDraw = sample(eisen, 1200, 42, 100).coefficients;
assert.ok(largeDraw.join('\n').length > 256 * 1024);
assert.deepEqual(parse(encode(largeDraw, 'sparse'), 'sparse'), largeDraw);
checkEisenstein(1200, 100, 42);

// A real draw above 2 MiB. The digest pins every coefficient, including signs.
const wide = sample(eisen, 4000, 2859365312, 200).coefficients;
const wire = wide.join('\n');
assert.equal(wire.length, 2108621);
assert.equal(createHash('sha256').update(wire).digest('hex'),
  '8505769ccb24306a38d77dad2e3961ef2337cfa1f01ea5b4485ccf015c979816');
for (const mode of ['sparse', 'dense']) {
  const text = encode(wide, mode);
  assert.ok(text.length <= limits.input);
  assert.deepEqual(parse(text, mode), wide);
}
checkEisenstein(4000, 200, 2859365312, wide);

// Exercise packed finite-field elimination and the scalar tails on both
// sides of several 64-byte boundaries. Check every coefficient independently.
for (const d of [63, 64, 65, 127, 128, 129, 255, 256, 257, 1025]) {
  checkEisenstein(d, 2, d);
}
console.log('Input forms, degree rules, Wasm factorization and all eight generators passed.');
