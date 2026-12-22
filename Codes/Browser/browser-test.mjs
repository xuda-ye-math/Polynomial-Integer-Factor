// With preview.py running, use a local Playwright install (see BUILD.md).
import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { readFile } from 'node:fs/promises';
import { createRequire } from 'node:module';
import { parse, product, families, fitDegree } from '../../Factor/polynomial.js';

const { chromium, firefox, webkit } = createRequire(import.meta.url)('playwright');
const home = new URL(process.argv[2] || 'http://127.0.0.1:8765/Polynomial-Integer-Factor/');
const calculator = new URL('Factor/', home);
const digest = createHash('sha256');
for (const file of ['prism.wasm', 'prism-mt.wasm']) {
  digest.update(await readFile(new URL('../../Factor/' + file, import.meta.url)));
}
const revision = '?v=' + digest.digest('hex').slice(0, 8);
const id = key => String(families.findIndex(f => f.key === key));
const launch = process.env.CHROME_BIN ? { executablePath: process.env.CHROME_BIN } : {};
const ready = async (page, timeout) => {
  await page.waitForSelector('#result:not([hidden]), #message.failed', { timeout });
  assert.equal(await page.isVisible('#verified'), true, await page.textContent('#message'));
};
async function download(page, button) {
  const [file] = await Promise.all([page.waitForEvent('download'), page.click(button)]);
  assert.ok(file.suggestedFilename().endsWith(button === '#save' ? '.json' : '.txt'));
  return readFile(await file.path(), 'utf8');
}
async function json(page) {
  const { timing, ...o } = JSON.parse(await download(page, '#save'));
  assert.ok(Number.isInteger(timing.threads) && timing.threads >= 1 && timing.threads <= 32);
  assert.ok(timing.factorMs >= 0 && timing.totalMs >= 0 && timing.factorMs <= timing.totalMs + 1);
  assert.ok((await page.textContent('#usedThreads')).includes('· ' + timing.threads + ' '));
  assert.equal(o.ring, 'Z[x]');
  assert.equal(o.productVerified, true);
  assert.equal(o.coefficientOrder, 'ascending');
  assert.equal(o.coefficients.length, o.degree + 1);
  assert.ok(o.coefficients.every(x => typeof x === 'string'));
  return o;
}
async function largeProduct(page) {
  const degree = 4000, factorCount = 200, seed = 2859365312;
  await page.fill('#degree', String(degree));
  await page.fill('#factorCount', String(factorCount));
  await page.fill('#seed', String(seed));
  await page.click('#sample');
  await ready(page, 95000);
  const data = await json(page);
  assert.deepEqual(data.sample, { family: 'eisen', degree, factorCount, seed });
  assert.equal(data.factors.length, factorCount);
  assert.equal(data.degree, degree);
  assert.ok(data.coefficients.join('\n').length > 2 * 1024 * 1024);
  console.log(page.context().browser().browserType().name(), 'Eisenstein', degree, factorCount,
    'verified in', await page.innerText('#runtime'));
  assert.match(await page.innerText('#preview'), /…/);
  assert.match(await page.innerText('#expression'), /…/);
  const input = await download(page, '#saveInput');
  assert.equal(input, await page.inputValue('#input'));
  assert.deepEqual(parse(input, 'sparse'), data.coefficients);
  const full = product(data);
  assert.equal(await download(page, '#saveText'), full);
  await page.click('#copy');
  assert.equal(await page.textContent('#fullText'), full);
  await page.click('#expand');
  assert.equal(await page.locator('#expression .part').count(), factorCount);
  assert.doesNotMatch(await page.innerText('#expression'), /…/);
  await page.click('#expand');
  assert.match(await page.innerText('#expression'), /…/);
  await page.click('input[value=dense]+span');
  await page.selectOption('#order', 'descending');
  assert.deepEqual(parse(await download(page, '#saveInput'), 'dense', true), data.coefficients);
  assert.equal(await download(page, '#saveText'), full);
  await page.click('input[value=sparse]+span');
  await geometry(page);
}
async function geometry(page, first = false) {
  const view = await page.evaluate(() => {
    const box = s => document.querySelector(s).getBoundingClientRect();
    const expression = document.querySelector('#expression');
    return {
      stacked: box('.editor').bottom < box('.output').top,
      aligned: Math.abs(box('.editor').width - box('.output').width) < 1,
      overflow: document.documentElement.scrollWidth - innerWidth,
      clipped: expression.scrollWidth - expression.clientWidth,
      below: box('#expression').bottom - innerHeight,
      counts: document.querySelectorAll('.workspace>section').length,
      countFits: !box('#factorCount').width || (box('#degree').right < box('#factorCountField').left
        && box('#factorCount').right < box('#sample').left),
    };
  });
  const details = JSON.stringify(view);
  assert.ok(view.stacked && view.aligned && view.counts === 2, details);
  assert.ok(view.overflow < 2 && view.clipped < 2 && view.countFits, details);
  if (first) assert.ok(view.below < 2, details);
}
async function checkInputCopy(page, engine, selection) {
  const original = await page.inputValue('#input');
  if (selection) await page.locator('#input').evaluate(el => {
    el.focus();
    el.setSelectionRange(1, 5);
  });
  await page.click('#copyInput');
  await page.waitForSelector('#copyInput.copied');
  const copied = engine === chromium
    ? await page.evaluate(() => navigator.clipboard.readText())
    : await page.evaluate(() => window.copiedText);
  assert.equal(copied, selection ? original.slice(1, 5) : original);
  assert.equal(await page.inputValue('#input'), original);
  assert.ok(await page.isVisible('#verified'));
}
async function eisenstein(page) {
  await page.selectOption('#family', id('eisen'));
  await page.fill('#degree', '24');
  await page.fill('#factorCount', '5');
  await page.fill('#seed', '42');
  await page.press('#factorCount', 'Enter');
  await ready(page);
  const drawn = await json(page);
  assert.deepEqual(drawn.sample, { family: 'eisen', degree: 24, factorCount: 5, seed: 42 });
  assert.equal(drawn.factors.length, 5);
  const degrees = drawn.factors.map(f => f.coefficients.length - 1);
  assert.ok(degrees[0] < degrees.at(-1));
  assert.ok((await page.textContent('#content')).includes(degrees.join(' + ') + ' = 24'));
  await page.fill('#factorCount', '2');
  await page.selectOption('#family', id('dense'));
  assert.ok(await page.isHidden('#factorCount'));
  assert.ok(await page.isDisabled('#factorCount'));
  assert.deepEqual(await json(page), drawn);
  await page.fill('#degree', '3');
  await page.click('#reuse');
  assert.equal(await page.inputValue('#family'), id('eisen'));
  assert.equal(await page.inputValue('#factorCount'), '5');
  assert.equal(await page.getAttribute('#factorCount', 'max'), '24');
  await page.click('#sample');
  await ready(page);
  assert.deepEqual(await json(page), drawn);
  await page.fill('#factorCount', '');
  await page.click('#sample');
  assert.equal(await page.getAttribute('#factorCount', 'aria-invalid'), 'true');
  await page.click('#language');
  assert.match(await page.textContent('#sampleError'), /因子数/);
  await page.fill('#factorCount', '1');
  await page.click('#sample');
  await ready(page);
  assert.match(await page.innerText('#content'), /不可约/);
  assert.equal((await json(page)).factors.length, 1);
  await page.click('#language');
  assert.match(await page.innerText('#content'), /Irreducible/);
  await page.fill('#factorCount', '5');
  await page.fill('#degree', '3');
  await page.click('#sample');
  await ready(page);
  assert.equal(await page.inputValue('#factorCount'), '3');
  assert.match(await page.innerText('#adjusted'), /5 → 3/);
  await page.click('#language');
  assert.match(await page.innerText('#adjusted'), /因子数 5 → 3/);
  await page.click('#language');
  assert.deepEqual((await json(page)).factors.map(f => f.coefficients.length), [2, 2, 2]);
  await page.fill('#degree', '1');
  await page.click('#sample');
  await ready(page);
  assert.equal(await page.inputValue('#factorCount'), '1');
  const prior = await page.inputValue('#input');
  await page.fill('#degree', '4096');
  await page.fill('#factorCount', '4096');
  await page.click('#sample');
  await page.waitForSelector('#message.failed', { timeout: 65000 });
  assert.match(await page.textContent('#message'), /input limit/);
  assert.equal(await page.inputValue('#input'), prior);
  await page.click('#reuse');
  await page.click('#sample');
  await ready(page);
  assert.equal(await page.inputValue('#input'), prior);
}
async function functional(engine) {
  const browser = await engine.launch(engine === chromium ? launch : {});
  try {
    const page = await browser.newPage({ viewport: { width: 1280, height: 768 } });
    page.setDefaultTimeout(9000);
    const errors = [], unwanted = [];
    page.on('pageerror', e => errors.push(e.message));
    page.on('request', req => {
      const url = new URL(req.url());
      if (url.protocol === 'blob:' || url.protocol === 'data:') return;
      const module = url.pathname.startsWith(calculator.pathname) &&
        /\.(js|wasm|css)$/.test(url.pathname);
      const validQuery = module ? url.search === revision : ['', '?lang=zh'].includes(url.search);
      if (url.origin !== home.origin || req.method() !== 'GET' || !validQuery) {
        unwanted.push(req.url());
      }
    });
    await page.goto(home.href);
    await page.click('nav .calculator');
    await ready(page);
    if (engine === chromium) {
      await page.context().grantPermissions(['clipboard-read', 'clipboard-write'], { origin: home.origin });
    } else {
      await page.evaluate(() => Object.defineProperty(navigator, 'clipboard', {
        configurable: true, value: { writeText: async text => { window.copiedText = text; } },
      }));
    }
    assert.equal(page.url(), calculator.href);
    const limit = await page.evaluate(() => Math.min(8, navigator.hardwareConcurrency || 1));
    if (limit > 1) {
      assert.ok(await page.evaluate(() => crossOriginIsolated && typeof SharedArrayBuffer === 'function'));
      assert.equal(await page.inputValue('#threads'), '0');
      assert.equal(await page.textContent('#usedThreads'), '· ' + limit + ' threads');
    }
    assert.equal(await page.inputValue('#family'), id('eisen'));
    assert.equal(await page.locator('#family option', { hasText: 'Eisenstein' }).count(), 1);
    assert.equal(await page.inputValue('#factorCount'), '2');
    await page.evaluate(() => document.fonts.ready);
    await geometry(page, true);
    await page.setViewportSize({ width: 320, height: 640 });
    await geometry(page, true);
    const height = (await page.locator('#syntax').boundingBox()).height;
    await checkInputCopy(page, engine);
    assert.equal((await page.locator('#syntax').boundingBox()).height, height);
    await page.setViewportSize({ width: 1280, height: 768 });
    await checkInputCopy(page, engine);
    await checkInputCopy(page, engine, true);
    const start = await json(page);
    assert.equal(start.degree, 5);
    assert.equal(start.factors.length, 3);
    if (limit > 1) {
      for (const count of ['1', '2', '0']) {
        await page.selectOption('#threads', count);
        await page.click('#factor');
        await ready(page);
        assert.deepEqual(await json(page), start);
        const n = Number(count) || limit;
        assert.equal(await page.textContent('#usedThreads'), '· ' + n + (n === 1 ? ' thread' : ' threads'));
      }
    }
    assert.equal(await download(page, '#saveText'), product(start));
    assert.ok(await page.isHidden('#saveInput'));
    assert.equal(await page.locator('#expression .part').count(), 3);
    assert.equal(await page.locator('#expression .part>sup').innerText(), '2');
    assert.ok(await page.isHidden('#content'));
    assert.equal(await page.locator('.output table').count(), 0);
    await page.click('#language');
    assert.equal(await page.getAttribute('html', 'lang'), 'zh-CN');
    assert.equal(await page.innerText('#resultTitle'), '分解结果');
    assert.deepEqual(await json(page), start);
    await page.click('#language');
    await page.click('#next');
    await ready(page);
    assert.equal((await json(page)).content, '-6');
    await page.selectOption('#example', 'project');
    await ready(page);
    const quartic = await json(page);
    assert.equal(quartic.factors.length, 2);
    await page.click('input[value=dense]+span');
    assert.equal(await page.inputValue('#input'), '[4, 0, 5, 0, 1]');
    await page.selectOption('#order', 'descending');
    assert.equal(await page.inputValue('#input'), '[1, 0, 5, 0, 4]');
    await checkInputCopy(page, engine);
    assert.deepEqual(await json(page), quartic);
    await page.fill('#input', '1, 0, 9007199254740994, 0, 9007199254740993');
    assert.equal(await page.isHidden('#verified'), true);
    await page.press('#input', 'Control+Enter');
    await ready(page);
    const big = await json(page);
    assert.equal(big.coefficients[0], '9007199254740993');
    assert.match(product(big), /9007199254740993/);
    await page.click('input[value=sparse]+span');
    assert.deepEqual(parse(await page.inputValue('#input'), 'sparse'), big.coefficients);
    await page.click('#clear');
    assert.equal(await page.inputValue('#input'), '');
    assert.ok(await page.isDisabled('#copyInput'));
    for (const bad of ['0', 'x^4097', 'x^-3', '1/2*x', '<b>']) {
      await page.fill('#input', bad);
      assert.ok(await page.isVisible('#inputError'));
      await page.click('#factor');
      assert.ok(await page.isHidden('#result'));
    }
    await page.fill('#input', '6:1, 0:1');
    await page.click('#factor');
    await ready(page);
    assert.equal((await json(page)).factors.length, 2);
    await page.fill('#input', '-1234');
    await page.click('#factor');
    await ready(page);
    assert.equal((await json(page)).content, '-1234');
    await page.selectOption('#example', 'irreducible');
    await ready(page);
    assert.match(await page.innerText('#content'), /Irreducible/);
    // Exercise the manual copy fallback even when clipboard permission is available.
    await page.evaluate(() => Object.defineProperty(navigator, 'clipboard', { value: undefined }));
    await page.click('#copyInput');
    assert.ok(await page.isVisible('#copyHint'));
    assert.ok(await page.locator('#input').evaluate(el =>
      el.selectionStart === 0 && el.selectionEnd === el.value.length));
    await page.click('#copy');
    assert.equal(await page.innerText('#fullText'), product(await json(page)));

    await page.selectOption('#family', id('sd'));
    assert.equal(await page.inputValue('#degree'), '8');
    await page.press('#degree', 'ArrowUp');
    assert.equal(await page.inputValue('#degree'), '16');
    await page.press('#degree', 'ArrowDown');
    assert.equal(await page.inputValue('#degree'), '8');
    for (const [key, d, expected] of [['sd', 9, 8], ['sd', 12, 16], ['quad', 13, 14],
      ['repeated', 13, 18], ['eisen', 5, 5]]) {
      await page.selectOption('#family', id(key));
      await page.fill('#seed', '4294967295');
      await page.fill('#degree', String(d));
      await page.click('#sample');
      await ready(page);
      assert.equal(await page.inputValue('#degree'), String(expected));
      assert.equal(await page.textContent('#adjusted'), d === expected ? '' : 'd = ' + d + ' → ' + expected);
      const drawn = await json(page);
      const sample = { family: key, degree: expected, seed: 4294967295 };
      if (key === 'eisen') sample.factorCount = 2;
      assert.deepEqual(drawn.sample, sample);
      assert.deepEqual(parse(await page.inputValue('#input'), 'sparse'), drawn.coefficients);
      assert.equal(await page.locator('#expression .part').count(), drawn.factors.length);
      await geometry(page);
    }
    const last = await page.inputValue('#input');
    await page.fill('#seed', '4294967296');
    await page.click('#sample');
    assert.ok(await page.isVisible('#sampleError'));
    await page.click('#language');
    assert.match(await page.textContent('#sampleError'), /种子/);
    await page.click('#language');
    await page.click('#reuse');
    assert.equal(await page.textContent('#sampleError'), '');
    await page.press('#degree', 'Enter');
    await ready(page);
    assert.equal(await page.inputValue('#input'), last);
    await eisenstein(page);
    await largeProduct(page);
    await page.selectOption('#family', id('linear'));
    await page.fill('#degree', '96');
    await page.click('#sample');
    await ready(page);
    assert.equal(await page.locator('#expression .part').count(), 96);
    await page.click('#expand');
    assert.equal(await page.getAttribute('#expand', 'aria-expanded'), 'true');
    assert.ok(await page.evaluate(() => {
      const el = document.querySelector('#expression');
      return el.clientHeight >= el.scrollHeight - 1 && !el.innerText.includes('…');
    }));
    await geometry(page);
    await page.click('#expand');
    await page.fill('#input', 'x^2 + ' + '9'.repeat(500));
    await page.click('#factor');
    await ready(page);
    await geometry(page);
    assert.ok((await page.textContent('#expression')).includes('9'.repeat(500)));
    await page.goto(new URL('index-zh.html', home).href);
    await page.click('nav .calculator');
    await ready(page);
    assert.equal(await page.getAttribute('html', 'lang'), 'zh-CN');
    await page.setViewportSize({ width: 320, height: 640 });
    await geometry(page, true);
    assert.deepEqual(await json(page), start);
    assert.deepEqual(errors, []);
    assert.deepEqual(unwanted, []);
    console.log(engine.name(), browser.version(), 'calculator, generators, layout and JSON passed');
  } finally {
    await browser.close();
  }
}
for (const engine of [chromium, firefox, webkit]) await functional(engine);

async function parallelRecovery(browser) {
  const page = await browser.newPage();
  await page.addInitScript(() => Object.defineProperty(navigator, 'hardwareConcurrency', { value: 3 }));
  await page.goto(calculator.href);
  await ready(page);
  assert.equal(await page.textContent('#usedThreads'), '· 3 threads');
  await page.selectOption('#threads', '1');
  await page.fill('#degree', '128');
  await page.fill('#factorCount', '7');
  await page.fill('#seed', '42');
  await page.click('#sample');
  await ready(page);
  const serial = await json(page);
  const parallelWasm = '**/prism-mt.wasm' + revision;
  let blocked = 0;
  await page.route(parallelWasm, r => {
    ++blocked;
    return r.fulfill({ status: 404, body: 'missing threaded module' });
  });
  await page.selectOption('#threads', '0');
  await page.click('#sample');
  await ready(page);
  assert.ok(blocked > 0);
  assert.equal(await page.textContent('#usedThreads'), '· 1 thread');
  assert.equal(await page.inputValue('#threads'), '1');
  assert.deepEqual(await json(page), serial);
  await page.unroute(parallelWasm);
  await page.selectOption('#threads', '0');
  await page.click('#sample');
  await ready(page);
  assert.equal(await page.textContent('#usedThreads'), '· 3 threads');
  assert.deepEqual(await json(page), serial);
  await page.close();
  console.log('Three-core limit, missing parallel module, serial fallback and parallel retry passed');
}

// Check the compact layout and failure recovery in a real worker.
async function interaction() {
  const browser = await chromium.launch(launch);
  try {
    await parallelRecovery(browser);
    // This context also checks that the serial build works on static hosts
    // when the user has turned service workers off.
    const page = await browser.newPage({ viewport: { width: 390, height: 844 }, serviceWorkers: 'block' });
    page.setDefaultTimeout(7000);
    await page.goto(calculator.href);
    await ready(page);
    assert.equal(await page.inputValue('#threads'), '1');
    assert.equal(await page.textContent('#usedThreads'), '· 1 thread');
    for (const lang of ['en', 'zh-CN']) {
      if ((await page.getAttribute('html', 'lang')) !== lang) await page.click('#language');
      await page.evaluate(() => document.fonts.ready);
      for (const [width, height] of [[320, 640], [375, 720], [390, 844], [600, 800],
        [731, 760], [768, 768], [960, 800], [1024, 768], [1280, 600], [1366, 768], [1920, 1080]]) {
        await page.setViewportSize({ width, height });
        await geometry(page, true);
      }
    }
    await page.setViewportSize({ width: 375, height: 760 });
    assert.ok(await page.isVisible('#options') && await page.isHidden('#seed'));
    await page.click('#options');
    await page.fill('#seed', '42');
    await page.click('#options');
    for (const [index, family] of families.entries()) {
      await page.selectOption('#family', String(index));
      assert.equal(await page.isVisible('#factorCount'), family.key === 'eisen');
      if (family.key === 'eisen') await page.fill('#factorCount', '4');
      await page.fill('#degree', '13');
      await page.click('#sample');
      await ready(page);
      const d = fitDegree(family, 13);
      assert.equal(await page.inputValue('#degree'), String(d));
      const c = parse(await page.inputValue('#input'), 'sparse');
      assert.equal(c.length - 1, d);
      assert.match(await page.textContent('#reuse'), /42$/);
      if (family.key === 'eisen') assert.equal((await json(page)).factors.length, 4);
      if (family.powers) {
        const draw = await json(page);
        assert.deepEqual(draw.sample, { family: family.key, seed: 42, degree: d });
        assert.deepEqual(draw.coefficients, c);
      }
      await geometry(page);
    }
    await page.click('#reuse');
    assert.equal(await page.inputValue('#seed'), '42');
    assert.ok(await page.isVisible('#seed'));
    await page.fill('#degree', '');
    await page.click('#sample');
    assert.ok(await page.isVisible('#sampleError'));
    await page.fill('#degree', '7');
    await page.press('#degree', 'Enter');
    await ready(page);
    assert.equal((await json(page)).degree, 8);
    console.log('Both languages, phone through desktop layouts and eight mobile draws passed');

    // Hold only the worker script, then stop the initial example before it runs.
    const worker = '**/worker.js' + revision;
    let paused;
    const blocked = new Promise(resolve => { paused = resolve; });
    await page.route(worker, route => paused(route));
    await page.goto(calculator.href, { waitUntil: 'domcontentloaded' });
    const route = await Promise.race([blocked, page.waitForTimeout(5000).then(() => null)]);
    assert.ok(route, 'worker script was not requested');
    await page.click('#stop');
    await page.unroute(worker);
    await route.abort().catch(() => {});
    assert.match(await page.textContent('#message'), /Stopped/);
    await page.fill('#input', 'x^3-1');
    await page.click('#factor');
    await ready(page);
    assert.equal((await json(page)).degree, 3);
    // Test a genuine load error and retry without refreshing the page.
    const wasm = '**/prism.wasm' + revision;
    await page.route(wasm, r => r.fulfill({ status: 404, body: 'missing module' }));
    await page.reload();
    await page.waitForSelector('#message.failed');
    assert.match(await page.textContent('#message'), /could not load/);
    await page.unroute(wasm);
    await page.click('#factor');
    await ready(page);
    await page.fill('#input', 'x^12 - 1');
    await page.evaluate(() => {
      document.querySelector('#factor').click();
      document.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape' }));
    });
    assert.match(await page.textContent('#message'), /Stopped/);
    await page.fill('#input', 'x^6 + 1');
    await page.click('#factor');
    await ready(page);
    assert.equal((await json(page)).degree, 6);
    console.log('Stop, failed module download, retry and worker replacement passed');
  } finally {
    await browser.close();
  }
}
await interaction();
