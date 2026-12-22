// Replay the same input through the calculator. Output is JSON Lines.
import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { readFile } from 'node:fs/promises';
import { createRequire } from 'node:module';

const { chromium, firefox, webkit } = createRequire(import.meta.url)('playwright');
const home = new URL(process.argv[2] || 'http://127.0.0.1:8765/Polynomial-Integer-Factor/');
const rounds = Number(process.env.ROUNDS || 5);
assert.ok(Number.isInteger(rounds) && rounds >= 1);
const browsers = { chromium, firefox, webkit };
const names = (process.env.BROWSERS || 'chromium,firefox,webkit').split(',');
const sample = { family: 'eisen', degree: 4000, factorCount: 100, seed: 2859365312 };
const inputHash = '70c8a7d4b0db4ebe63da77d7acdb8986714a65559022ec4ad215d2a7026febd5';
const hash = text => createHash('sha256').update(text).digest('hex');
const print = row => console.log(JSON.stringify(row));
function median(values) {
  const a = values.slice().sort((x, y) => x - y);
  return (a[Math.floor((a.length - 1) / 2)] + a[Math.floor(a.length / 2)]) / 2;
}
async function ready(page) {
  await page.waitForSelector('#verified:not([hidden]), #message.failed', { timeout: 95000 });
  assert.ok(await page.isVisible('#verified'), await page.textContent('#message'));
}
async function prepare(browser, mode) {
  // Two pages retain their own warm workers. Only one runs at any time.
  const page = await browser.newPage({ viewport: { width: 1280, height: 800 } });
  await page.goto(new URL('Factor/', home).href);
  await ready(page);
  const reported = await page.evaluate(() => navigator.hardwareConcurrency || 1);
  const threads = mode === 'auto' ? Math.min(8, reported) : 1;
  assert.ok(reported > 1 && await page.evaluate(() => crossOriginIsolated),
    'This timing comparison requires shared memory and at least two available cores');
  assert.equal(await page.inputValue('#threads'), '0', 'Automatic threading unavailable');
  if (mode === 'single') await page.selectOption('#threads', '1');
  for (const [id, value] of Object.entries(sample)) {
    if (id !== 'family') await page.fill('#' + id, String(value));
  }
  return { page, mode, threads, reported };
}
let expectedProduct;
async function measure({ page, mode, threads, reported }, round) {
  await page.bringToFront();
  await page.click('#sample');
  await ready(page);
  const [download] = await Promise.all([page.waitForEvent('download'), page.click('#save')]);
  const data = JSON.parse(await readFile(await download.path(), 'utf8'));
  await download.delete();
  assert.deepEqual(data.sample, sample);
  assert.equal(data.productVerified, true);
  assert.equal(data.content, '1');
  assert.equal(data.factors.length, sample.factorCount);
  assert.equal(hash(data.coefficients.join('\n')), inputHash);
  const canonical = data.factors.map(f => JSON.stringify([f.multiplicity, f.coefficients])).sort();
  const product = hash(JSON.stringify(canonical));
  expectedProduct ??= product;
  assert.equal(product, expectedProduct, 'Different factorization');
  assert.equal(data.timing.threads, threads, 'The worker did not use the requested limit');
  const { factorMs, totalMs } = data.timing;
  assert.ok(factorMs > 0 && totalMs > 0 && factorMs <= totalMs + 1);
  return { round, mode, reported, threads, factorMs, totalMs, product };
}
for (const name of names) {
  assert.ok(Object.hasOwn(browsers, name), name);
  const launch = name === 'chromium' && process.env.CHROME_BIN ? { executablePath: process.env.CHROME_BIN } : {};
  const browser = await browsers[name].launch(launch);
  try {
    const info = { browser: name, version: browser.version() };
    const pages = [await prepare(browser, 'single'), await prepare(browser, 'auto')];
    const results = [];
    for (let round = 0; round <= rounds; ++round) {
      for (const item of pages) {
        const row = await measure(item, round);
        print({ ...info, ...row });
        if (round) results.push(row);
      }
      pages.reverse();
    }
    const summary = {};
    for (const { mode, threads } of pages) {
      const rows = results.filter(r => r.mode === mode);
      summary[mode] = { threads, factorMs: median(rows.map(r => r.factorMs)), totalMs: median(rows.map(r => r.totalMs)) };
    }
    print({ ...info, sample, inputHash, rounds, median: summary,
      factorSpeedup: summary.single.factorMs / summary.auto.factorMs,
      totalSpeedup: summary.single.totalMs / summary.auto.totalMs });
  } finally {
    await browser.close();
  }
}
