import { parse, encode, describe, product, fitDegree, validDegree, limits, families } from './polynomial.js?v=087e16ea';

const $ = id => document.getElementById(id);
const input = $('input');
const previewLimit = 8192;
const examples = {
  project: 'x^4 + 5x^2 + 4',
  repeated: 'x^5 - 2x^3 + 2x^2 - 3x + 2',
  content: '-6x^6 + 12x^5 - 12x^4 + 12x^3 - 6x^2',
  sparse: 'x^64 + 4',
  large: 'x^4 + 9007199254740994x^2 + 9007199254740993',
  irreducible: 'x^7 - 2',
};
const labels = {
  dense: ['Random dense', '随机稠密多项式'],
  few: ['Trinomial', '随机三项式'],
  binary: ['Coefficients ±1', '系数为 ±1'],
  eisen: ['Eisenstein', '艾森斯坦'],
  repeated: ['Repeated factors', '含重因子的多项式'],
  linear: ['Linear factors', '一次因子乘积'],
  sd: ['Swinnerton–Dyer', 'Swinnerton–Dyer'],
  quad: ['Quadratic factors', '二次因子乘积'],
};
const descriptions = {
  dense: ['Monic with signed coefficients of magnitude below 4096.', '首一多项式，其余系数的绝对值小于 4096。'],
  few: ['A leading term, one random intermediate power and a nonzero constant.', '包含首项、一个随机中间项和非零常数项。'],
  binary: ['Monic with all remaining coefficients chosen from −1 and 1.', '首一多项式，其余系数从 −1 和 1 中抽取。'],
  eisen: ['Choose 1 for an irreducible polynomial, or up to d factors with random degrees.', '因子数可取 1 到 d。填 1 生成不可约多项式，填多个则随机分配次数。'],
  repeated: ['A square, a cube and a power of x, multiplied by −45.', '两个随机多项式的平方和立方相乘，再乘以 x 的幂和 −45。'],
  linear: ['A product of monic linear polynomials with distinct negative roots.', '由不同负整数根生成的一次因子的乘积。'],
  sd: ['Signed sums of square roots of distinct primes, followed by an integer shift.', '取不同素数平方根的带符号和为根，再作整数平移。'],
  quad: ['Monic quadratic factors with negative discriminants.', '由判别式为负的首一二次多项式相乘得到。'],
};
const errors = {
  empty: ['Enter a polynomial to factor.', '请输入待分解的多项式。'],
  zero: ['The zero polynomial has no unique factorization.', '零多项式没有唯一的因式分解。'],
  sparse: ['Use sums of terms such as 3x^2 - x + 1, with nonnegative integer powers.', '请按 3x^2 - x + 1 的形式输入，指数须为非负整数。'],
  pairs: ['Use exponent:coefficient pairs, for example 4:1, 2:5, 0:4.', '请输入「次数:系数」对，例如 4:1, 2:5, 0:4。'],
  dense: ['Include every coefficient. Use 0 for a missing power.', '请写出每个系数，缺项补 0。'],
  integer: ['Coefficients must be integers written in decimal.', '系数必须是十进制整数。'],
  degree: ['The largest allowed degree is 4096.', '次数不能超过 4096。'],
  digits: ['Each coefficient can have at most 8192 decimal digits.', '每个系数最多 8192 位十进制数字。'],
  size: ['The input or expanded list exceeds 4,194,304 characters.', '输入或展开后的系数表超过 4,194,304 个字符。'],
  terms: ['Use at most 8192 terms before combining like powers.', '合并同类项前最多可输入 8192 项。'],
  seed: ['Use an integer seed from 0 to 4294967295, or leave it blank.', '种子须为 0 到 4294967295 之间的整数，也可留空。'],
  sampleDegree: ['Enter a degree for this family.', '请输入此类多项式的次数。'],
  factorCount: ['Enter a factor count from 1 to d.', '请输入 1 到 d 之间的因子数。'],
  sampleSize: ['This sample exceeds the browser input limit. Reduce the degree or factor count.', '算例超过浏览器输入上限，请减小次数或因子数。'],
  load: ['Prism could not load. Check the connection and use a current browser with WebAssembly enabled, then retry.', '无法加载 Prism。请检查网络连接，使用已启用 WebAssembly 的新版浏览器重试。'],
  timeout: ['The 30-second limit was reached. Try a smaller input or use the native library.', '计算超过 30 秒。请尝试更小的输入，或使用本地 C++ 库。'],
  generation: ['Could not draw this sample. Check the degree and try again.', '抽样失败，请检查次数并重试。'],
  verification: ['The product check failed. No factors will be shown.', '乘积验证未通过，结果已丢弃。'],
  output: ['The result exceeds the 4 MiB display limit. Use the native library.', '结果超过 4 MiB 的输出上限，请使用本地库。'],
  engine: ['Prism could not finish this input. Try a smaller example or the native library.', 'Prism 未能完成计算，请尝试更小的输入或使用本地库。'],
  limit: ['The precision limit was reached. Try a smaller example.', '已达到精度限制，请尝试较小的算例。'],
  invalid: ['Check the input format and try again.', '请检查输入格式后重试。'],
  stopped: ['Stopped. You can edit the polynomial or run it again.', '已停止，可修改多项式或重新计算。'],
};
const idle = ['Factor the polynomial to see the result here.', '点击“分解”查看结果。'];
const language = () => new URL(location.href).searchParams.get('lang') === 'zh';
let zh = language();
const t = (en, cn) => zh ? cn : en;
const errorText = code => t(...(Object.hasOwn(errors, code) ? errors[code] : errors.engine));
const randomSeed = () => crypto.getRandomValues(new Uint32Array(1))[0];
const revision = new URL(import.meta.url).search;
const threads = $('threads');
const capacity = Math.max(1, Math.min(32, navigator.hardwareConcurrency || 1));
const automatic = Math.min(8, capacity);
const parallel = capacity > 1 && self.crossOriginIsolated && typeof SharedArrayBuffer === 'function';
if (parallel) {
  threads.prepend(new Option('', '0', true, true));
  for (let i = 2; i <= capacity; ++i) threads.add(new Option(String(i), String(i)));
  threads.value = '0';
}
const budget = () => Number(threads.value) || automatic;
const duration = ms => ms < 0.1 ? '< 0.1 ms' : ms < 1000 ? ms.toFixed(1) + ' ms' : (ms / 1000).toFixed(2) + ' s';

let mode = 'sparse', descending = false;
let coefficients, inputError, result, elapsed, lastDraw, drawnInput;
let worker, workerThreads, factorMs, fallback = false;
let phase = 'idle', failure, timer, copyTimer, inputCopyTimer;
const busy = () => phase === 'loading' || phase === 'running';
const selected = () => families[Number($('family').value)];

function translate() {
  document.documentElement.lang = zh ? 'zh-CN' : 'en';
  document.title = t('Prism · Integer polynomial factorization', 'Prism · 整系数多项式分解');
  document.querySelectorAll('[data-zh]').forEach(node => {
    node.dataset.en ??= node.textContent;
    node.textContent = zh ? node.dataset.zh : node.dataset.en;
  });
  $('language').textContent = t('中文', 'English');
  $('language').lang = $('language').hreflang = t('zh-CN', 'en');
  const other = new URL(location.href);
  if (zh) other.searchParams.delete('lang');
  else other.searchParams.set('lang', 'zh');
  $('language').href = other;
  $('brand').href = $('home').href = t('../', '../index-zh.html');
  $('credits').href = t('credits.html', 'credits.html?lang=zh');
  $('seed').placeholder = t('Random', '留空随机');
  $('factor').title = t('Factor (Ctrl/⌘ + Enter)', '分解 (Ctrl/⌘ + Enter)');
  $('save').title = t('Download exact coefficients as JSON', '下载精确系数的 JSON 文件');
  $('saveInput').title = t('Download the full input as TXT', '下载完整输入的 TXT 文件');
  $('saveText').title = t('Download the full factorization as TXT', '下载完整分解式的 TXT 文件');
  for (const id of ['saveInput', 'saveText', 'save']) $(id).setAttribute('aria-label', $(id).title);
  $('clear').title = t('Clear input', '清空输入');
  $('copyInput').title = t('Copy the input or selected text', '复制输入框中的多项式或选中文字');
  $('copy').title = t('Copy the full factorization', '复制完整分解式');
  $('reuse').title = t('Use this seed again', '复用这个种子');
  $('metrics').title = t('Degree and coefficient bit length', '次数与系数位长');
  if (parallel) threads.options[0].textContent = t('Auto', '自动') + ' (' + automatic + ')';
  for (const option of $('family').options) option.textContent = t(...labels[families[option.value].key]);
  familyHint();
  showAdjustment();
  showSampleError(sampleError);
  showInput();
  render();
}

function span(text, className = '') {
  const e = document.createElement('span');
  e.className = className;
  e.textContent = text;
  return e;
}

function exponent(power) {
  const sup = document.createElement('sup');
  sup.textContent = power;
  return sup;
}

// Shorten the typeset preview only. Clipboard and downloads always use
// the original editor text or the exact factorization from the worker.
function formula(c, shorten = false) {
  const node = span('', 'math');
  const powers = [];
  for (let k = c.length - 1; k >= 0; --k) if (c[k] !== '0') powers.push(k);
  if (shorten && powers.length > 6) powers.splice(3, powers.length - 5, null);
  for (const k of powers) {
    if (k === null) {
      node.append(span(' + …', 'ellipsis'));
      continue;
    }
    const negative = c[k][0] === '-';
    const abs = negative ? c[k].slice(1) : c[k];
    const term = span('', 'term');
    if (node.hasChildNodes()) term.append(negative ? ' −\u00a0' : ' +\u00a0');
    else if (negative) term.append('−');
    if (shorten && abs.length > 36) term.append(abs.slice(0, 10), span('…', 'ellipsis'), abs.slice(-8));
    else if (!k || abs !== '1') term.append(abs);
    if (k) {
      const x = document.createElement('i');
      x.textContent = 'x';
      term.append(x);
      if (k > 1) term.append(exponent(k));
    }
    node.append(term);
  }
  return node;
}

function read() {
  try {
    coefficients = parse(input.value, mode, descending);
    inputError = null;
  } catch (e) {
    coefficients = null;
    inputError = e.message;
  }
  showInput();
}

function showInput() {
  resetInputCopy();
  $('copyInput').disabled = !input.value;
  const longInput = coefficients && input.value.length > previewLimit;
  $('saveInput').hidden = !longInput;
  const sparse = mode === 'sparse';
  $('sparseHelp').hidden = !sparse;
  $('denseHelp').hidden = sparse;
  input.placeholder = sparse ? 'x^4 + 5x^2 + 4' : encode(['4','0','5','0','1'], mode, descending);
  const invalid = inputError && inputError !== 'empty';
  $('inputError').hidden = !invalid;
  $('inputError').textContent = invalid ? errorText(inputError) : '';
  input.setAttribute('aria-invalid', String(!!invalid));
  $('preview').replaceChildren();
  $('preview').scrollTop = 0;
  $('metrics').replaceChildren();
  if (coefficients) {
    const { degree, height } = describe(coefficients);
    $('preview').append(formula(coefficients, longInput));
    $('metrics').append(span('d', 'var'), ' = ' + degree, span('·', 'dot'),
                        span('H', 'var'), ' = ' + height);
  } else if (!invalid) {
    $('preview').append(span(t('Your polynomial will appear here.', '这里将显示多项式。'), 'muted'));
  }
}

function sizeExpression() {
  const el = $('expression');
  const expanded = el.classList.contains('expanded');
  $('expand').hidden = !expanded && !el.querySelector('.ellipsis') && el.scrollHeight <= el.clientHeight + 1;
  $('expand').setAttribute('aria-expanded', String(expanded));
  $('expand').textContent = expanded ? t('Collapse', '收起') : t('Expand full product', '展开完整乘积');
}
$('expand').onclick = () => {
  showResult(!$('expression').classList.contains('expanded'));
};
new ResizeObserver(sizeExpression).observe($('expression'));

function showResult(expanded = false) {
  const { content, factors } = result;
  const expr = $('expression');
  const shorten = !expanded && product(result).length > previewLimit;
  expr.classList.toggle('expanded', expanded);
  expr.replaceChildren();
  const constant = !factors.length;
  const showContent = content !== '1' || constant;
  const simple = content === '1' && factors.length === 1 && factors[0].multiplicity === 1;
  if (showContent) expr.append(formula([content], shorten));
  for (const [i, { coefficients: c, multiplicity: m }] of factors.entries()) {
    if (shorten && factors.length > 4 && i >= 2 && i < factors.length - 1) {
      if (i === 2) expr.append(span(' · …', 'ellipsis'));
      continue;
    }
    const color = 'f' + (i % 4);
    const el = span('', 'part ' + color);
    const wrap = !simple && !(c.length === 2 && c[0] === '0' && c[1] === '1');
    if (showContent || i > 0) el.append(span('·', 'multiply'));
    if (wrap) el.append('(');
    el.append(formula(c, shorten && (c.length > 40 || c.some(v => v.length > 36))));
    if (wrap) el.append(')');
    if (m > 1) el.append(exponent(m));
    expr.append(el);
  }
  let note = '';
  if (constant) note = t('Constant polynomial. There are no nonconstant factors.', '常数多项式，没有非常数因子。');
  else if (simple) note = t('Irreducible over the integers.', '在整数环上不可约。');
  else if (drawnInput?.factorCount) {
    note = factors.length + t(' distinct factors', ' 个不同的不可约因子');
    if (factors.length <= 12) {
      const degrees = factors.map(f => f.coefficients.length - 1);
      note += t(' · Degrees ', ' · 次数 ') + degrees.join(' + ') + ' = ' + drawnInput.degree;
    }
  }
  $('content').hidden = !note;
  $('content').textContent = note;
  $('full').hidden = true;
  $('full').open = false;
  $('fullText').textContent = '';
  $('runtime').textContent = duration(elapsed);
  $('usedThreads').textContent = '· ' + result.threads + t(result.threads === 1 ? ' thread' : ' threads', ' 线程');
  $('timingDetails').textContent = t('Factorization ', '纯分解 ') + duration(factorMs) +
    t(' · Total ', ' · 总耗时 ') + duration(elapsed);
  $('runtime').title = $('timingDetails').textContent;
  expr.scrollTop = 0;
  sizeExpression();
}

function revealResult() {
  const top = $('resultTitle').getBoundingClientRect().top;
  if (top < 12 || top > innerHeight - 165) {
    window.scrollBy({ top: top - Math.min(148, innerHeight / 4), behavior: 'instant' });
  }
}

function render() {
  const working = busy();
  $('factor').hidden = working;
  $('stop').hidden = !working;
  $('sample').disabled = working;
  threads.disabled = working || !parallel;
  threads.title = fallback ? t('Worker startup failed. Retried with one thread.', '多线程启动失败，已用单线程重试。') :
    parallel ? t('Thread limit for the next run', '下次分解的线程上限') :
    t('Only one thread is available in this browser.', '当前浏览器环境仅支持单线程。');
  $('timingDetails').hidden = !result;
  $('verified').hidden = $('actions').hidden = $('result').hidden = !result;
  $('message').hidden = !!result;
  $('message').classList.toggle('busy', working);
  $('message').classList.toggle('failed', !!failure && failure !== 'stopped');
  $('reuse').hidden = !lastDraw;
  if (lastDraw) $('reuse').textContent = t('Reuse seed ', '复用种子 ') + lastDraw.seed;
  clearTimeout(copyTimer);
  $('copyText').textContent = t('Copy', '复制');
  let status;
  if (result) {
    showResult();
    status = t('Product verified. Distinct factors: ', '乘积验证通过。不同因子数为 ') + result.factors.length;
  } else {
    status = failure ? errorText(failure) : phase === 'running' ? t('Factoring…', '正在分解…') :
      phase === 'loading' ? t('Loading Prism…', '正在载入 Prism…') : t(...idle);
    $('message').textContent = status;
  }
  $('announce').textContent = status;
}

function releaseWorker() {
  clearTimeout(timer);
  if (worker) worker.terminate();
  worker = null;
}

function abort(code = null) {
  releaseWorker();
  phase = 'idle';
  failure = code;
  result = null;
  render();
}

function setEditor(c) {
  let text = encode(c, mode, descending);
  if (text.length > limits.input) {
    mode = 'dense';
    text = (descending ? [...c].reverse() : c).join(' ');
    document.querySelector('input[value="dense"]').checked = true;
  }
  input.value = text;
  input.scrollTop = 0;
  coefficients = c;
  inputError = null;
  showInput();
}

// A new request supersedes any previous request, including a pending download.
// Termination is the hard deadline, even if native code cannot poll its clock.
function run(sample = null, seed = randomSeed(), initial = false) {
  if (busy()) abort();
  if (!sample && !coefficients) {
    failure = inputError;
    render();
    input.focus();
    return;
  }
  const count = budget();
  if (worker && workerThreads !== count) releaseWorker();
  result = failure = null;
  phase = worker ? 'running' : 'loading';
  render();
  // Only retry if the parallel module could not start. A timeout or a
  // failed product check must never trigger a second factorization.
  function failedLoad() {
    if (count === 1) return abort('load');
    releaseWorker();
    threads.value = '1';
    fallback = true;
    phase = 'idle';
    run(sample, seed, initial);
  }
  try {
    worker ??= new Worker(new URL('./worker.js' + revision, import.meta.url), { type: 'module' });
    workerThreads = count;
  } catch {
    return failedLoad();
  }
  const instance = worker;
  timer = setTimeout(failedLoad, 60000);
  instance.onerror = () => {
    if (worker !== instance) return;
    if (phase === 'loading') failedLoad();
    else abort('engine');
  };
  instance.onmessage = ({ data }) => {
    if (worker !== instance) return;
    clearTimeout(timer);
    if (data.type === 'error') return data.code === 'load' ? failedLoad() : abort(data.code);
    if (data.type === 'running') {
      if (sample) {
        setEditor(data.coefficients);
        drawnInput = lastDraw = { ...sample, seed };
      }
      phase = 'running';
      timer = setTimeout(() => abort('timeout'), 30000);
    } else if (data.type === 'result') {
      phase = 'idle';
      result = data.result;
      elapsed = data.elapsed;
      factorMs = data.factorMs;
    } else {
      return abort('engine');
    }
    render();
    if (!initial && data.type === 'result') revealResult();
  };
  instance.postMessage({ coefficients: sample ? null : coefficients, sample, seed, threads: count });
}

threads.onchange = () => {
  fallback = false;
  if (worker && workerThreads !== budget()) releaseWorker();
};

const degreeInput = $('degree');
const countInput = $('factorCount');
let previousDegree = degreeInput.valueAsNumber;
let sampleError, degreeChange = '', countChange = '';
function showSampleError(code) {
  sampleError = code;
  $('sampleError').hidden = !code;
  $('sampleError').textContent = code ? errorText(code) : '';
  degreeInput.setAttribute('aria-invalid', String(code === 'sampleDegree'));
  countInput.setAttribute('aria-invalid', String(code === 'factorCount'));
  $('seed').setAttribute('aria-invalid', String(code === 'seed'));
}
function clearAdjustment() {
  degreeChange = countChange = '';
  showAdjustment();
}
function showAdjustment() {
  const count = countChange && t('Factors ', '因子数 ') + countChange;
  $('adjusted').textContent = [degreeChange, count].filter(Boolean).join(' · ');
  $('adjusted').hidden = !degreeChange && !count;
}
function adjustCount(degree) {
  if (countInput.disabled || degree === null) return;
  countInput.max = degree;
  const requested = countInput.valueAsNumber;
  if (!Number.isFinite(requested)) return;
  const fitted = Math.min(degree, Math.max(1, Math.ceil(requested)));
  if (fitted !== requested) {
    countInput.value = fitted;
    countChange = requested + ' → ' + fitted;
    showAdjustment();
  }
}
function adjustDegree() {
  const requested = degreeInput.valueAsNumber;
  const fitted = fitDegree(selected(), requested);
  if (fitted === null) return null;
  previousDegree = fitted;
  if (fitted !== requested) {
    degreeInput.value = fitted;
    degreeChange = 'd = ' + requested + ' → ' + fitted;
    showAdjustment();
  }
  adjustCount(fitted);
  return fitted;
}

function familyHint() {
  const f = selected();
  const withCount = f.key === 'eisen';
  $('generate').classList.toggle('with-count', withCount);
  $('factorCountField').hidden = countInput.disabled = !withCount;
  const max = fitDegree(f, limits.degree);
  degreeInput.min = f.min;
  degreeInput.max = max;
  degreeInput.step = f.step ?? 1;
  const range = f.min + ' ≤ d ≤ ' + max;
  const note = f.powers ? t('Nearest power of 2, ties round up', '取最近的 2 的幂，距离相同时向上取') :
    f.step === 2 ? t('Round up to an even degree', '向上取偶数') :
    f.step ? t('Round up to a multiple of ' + f.step, '向上取到 ' + f.step + ' 的倍数') : '';
  $('sampleHint').textContent = t(...descriptions[f.key]);
  $('degreeRule').classList.toggle('restricted', !!note || !!f.max);
  $('degreeRule').textContent = range +
    (note ? t('. ', '，') + note : '') + t('.', '。');
}
function stepPower(d, up) {
  // Use the adjacent power in the requested direction, including when
  // the user starts from a pending edit between two powers.
  const x = Math.min(selected().max, Math.max(selected().min, d || selected().min));
  const k = up ? Math.floor(Math.log2(x)) + 1 : Math.ceil(Math.log2(x)) - 1;
  previousDegree = fitDegree(selected(), 2 ** k);
  degreeInput.value = previousDegree;
  clearAdjustment();
  showSampleError();
}
degreeInput.oninput = event => {
  const current = degreeInput.valueAsNumber;
  // Number spinners step by one even when the allowed degrees double.
  const spin = event.isTrusted && (!event.inputType || event.inputType === 'insertReplacementText');
  if (selected().powers && spin && validDegree(selected(), previousDegree)
      && Math.abs(current - previousDegree) === 1) {
    stepPower(previousDegree, current > previousDegree);
    return;
  }
  previousDegree = current;
  clearAdjustment();
};
degreeInput.onchange = adjustDegree;
countInput.oninput = clearAdjustment;
countInput.onchange = () => adjustCount(fitDegree(selected(), degreeInput.valueAsNumber));
degreeInput.onkeydown = event => {
  if (!selected().powers || !['ArrowUp', 'ArrowDown'].includes(event.key)) return;
  event.preventDefault();
  stepPower(degreeInput.valueAsNumber, event.key === 'ArrowUp');
};
function setOptions(open) {
  $('options').setAttribute('aria-expanded', String(open));
  $('generate').parentElement.classList.toggle('settings', open);
}
$('options').onclick = () => setOptions($('options').getAttribute('aria-expanded') !== 'true');

function changeFormat() {
  const nextMode = document.querySelector('input[name="mode"]:checked').value;
  const nextDescending = $('order').value === 'descending';
  if (coefficients && encode(coefficients, nextMode, nextDescending).length > limits.input) {
    document.querySelector('input[value="' + mode + '"]').checked = true;
    $('order').value = descending ? 'descending' : 'ascending';
    $('inputError').hidden = false;
    $('inputError').textContent = errorText('size');
    return;
  }
  mode = nextMode;
  descending = nextDescending;
  if (coefficients) setEditor(coefficients);
  else read();
  failure = null;
  render();
}

input.addEventListener('input', () => {
  if (busy()) abort();
  result = drawnInput = failure = null;
  read();
  render();
});
document.querySelector('fieldset').addEventListener('change', changeFormat);
$('order').addEventListener('change', changeFormat);
$('clear').onclick = () => {
  input.value = '';
  input.dispatchEvent(new Event('input'));
  input.focus();
};
function resetInputCopy() {
  clearTimeout(inputCopyTimer);
  if ($('copyInput').classList.contains('copied')) $('copyInputText').textContent = t('Copy input', '复制输入');
  $('copyInput').classList.remove('copied');
  $('copyHint').hidden = true;
}
$('copyInput').onclick = async () => {
  const { value, selectionStart: start, selectionEnd: end } = input;
  const hasSelection = start !== end;
  resetInputCopy();
  try {
    await navigator.clipboard.writeText(hasSelection ? value.slice(start, end) : value);
    if (input.value !== value) return;
    $('copyInputText').textContent = t('Copied', '已复制');
    $('copyInput').classList.add('copied');
    inputCopyTimer = setTimeout(resetInputCopy, 1800);
  } catch {
    if (input.value !== value) return;
    input.focus();
    input.setSelectionRange(hasSelection ? start : 0, hasSelection ? end : value.length);
    $('copyHint').textContent = t('Use Copy on the selected text.', '请复制输入框中已选中的文字。');
    $('copyHint').hidden = false;
  }
};
let exampleKey = 'repeated';
function chooseExample(key) {
  exampleKey = key;
  drawnInput = null;
  setEditor(parse(examples[key], 'sparse'));
  run();
}
$('next').onclick = () => {
  const keys = Object.keys(examples);
  chooseExample(keys[(keys.indexOf(exampleKey) + 1) % keys.length]);
};
$('example').onchange = () => {
  if ($('example').value) chooseExample($('example').value);
  $('example').value = '';
};
$('factor').onclick = () => { read(); run(); };
$('stop').onclick = () => abort('stopped');
input.onkeydown = e => {
  if (e.key === 'Enter' && (e.ctrlKey || e.metaKey)) {
    e.preventDefault();
    if (!busy()) $('factor').click();
  }
};
document.addEventListener('keydown', e => {
  if (e.key === 'Escape' && busy()) abort('stopped');
});

for (const [i, family] of families.entries()) {
  $('family').add(new Option(t(...labels[family.key]), i, family.key === 'eisen', family.key === 'eisen'));
}
$('family').onchange = () => {
  showSampleError();
  clearAdjustment();
  familyHint();
  adjustDegree();
};
$('generate').oninput = () => showSampleError();
$('generate').onsubmit = e => {
  e.preventDefault();
  if (busy()) return;
  const family = Number($('family').value);
  const degree = adjustDegree();
  const seed = $('seed').value.trim();
  if (!validDegree(selected(), degree)) {
    showSampleError('sampleDegree');
    degreeInput.focus();
    return;
  }
  const sample = { family, degree };
  if (!countInput.disabled) {
    if (!Number.isInteger(countInput.valueAsNumber)) {
      showSampleError('factorCount');
      countInput.focus();
      return;
    }
    sample.factorCount = countInput.valueAsNumber;
  }
  if (seed && (!/^\d+$/.test(seed) || Number(seed) > 4294967295)) {
    showSampleError('seed');
    setOptions(true);
    $('seed').focus();
    return;
  }
  showSampleError();
  run(sample, seed ? Number(seed) : randomSeed());
};
$('reuse').onclick = () => {
  $('family').value = lastDraw.family;
  degreeInput.value = previousDegree = lastDraw.degree;
  if (lastDraw.factorCount) countInput.value = lastDraw.factorCount;
  $('seed').value = lastDraw.seed;
  showSampleError();
  clearAdjustment();
  familyHint();
  adjustCount(lastDraw.degree);
  setOptions(true);
  $('seed').select();
};

$('full').ontoggle = () => {
  if (result && $('full').open) $('fullText').textContent = product(result);
};
$('copy').onclick = async () => {
  const current = result;
  const text = product(current);
  try {
    await navigator.clipboard.writeText(text);
    if (current !== result) return;
    $('copyText').textContent = t('Copied', '已复制');
    clearTimeout(copyTimer);
    copyTimer = setTimeout(() => { $('copyText').textContent = t('Copy', '复制'); }, 1800);
  } catch {
    if (current !== result) return;
    // Keep manual copy available on HTTP or when clipboard access is denied.
    $('full').hidden = false;
    $('full').open = true;
    $('fullText').textContent = text;
    $('fullText').focus();
    const range = document.createRange();
    range.selectNodeContents($('fullText'));
    const selection = window.getSelection();
    selection.removeAllRanges();
    selection.addRange(range);
  }
};
function download(filename, text, type = 'text/plain;charset=utf-8') {
  const link = document.createElement('a');
  link.href = URL.createObjectURL(new Blob([text], { type }));
  link.download = filename;
  document.body.appendChild(link);
  link.click();
  link.remove();
  setTimeout(() => URL.revokeObjectURL(link.href), 3000);
}
$('saveInput').onclick = () => {
  download('prism-input-degree-' + (coefficients.length - 1) + '.txt', input.value);
};
$('saveText').onclick = () => {
  download('prism-factors-degree-' + (coefficients.length - 1) + '.txt', product(result));
};
$('save').onclick = () => {
  const { degree, height } = describe(coefficients);
  const data = {
    ring: 'Z[x]', coefficientOrder: 'ascending', degree, height, coefficients,
    sample: drawnInput && { ...drawnInput, family: families[drawnInput.family].key },
    content: result.content, factors: result.factors, productVerified: true,
    timing: { threads: result.threads, factorMs, totalMs: elapsed },
  };
  download('prism-degree-' + degree + '.json', JSON.stringify(data, null, 2) + '\n', 'application/json');
};

$('language').onclick = event => {
  if (event.ctrlKey || event.metaKey || event.shiftKey || event.altKey) return;
  event.preventDefault();
  history.replaceState(null, '', $('language').href);
  zh = language();
  translate();
};
// On static hosting, isolate only the calculator. One navigation is needed
// after the first installation. Never reload over a user's edit or action.
async function start() {
  read();
  translate();
  let touched = false;
  const interact = () => { touched = true; };
  const events = ['input', 'pointerdown', 'keydown', 'click'];
  if (capacity > 1 && self.crossOriginIsolated === false && self.isSecureContext &&
      window.top === window && 'serviceWorker' in navigator) {
    const key = 'prism-isolation-attempt';
    let timer;
    try {
      if (!navigator.serviceWorker.controller && !sessionStorage.getItem(key)) {
        for (const name of events) document.addEventListener(name, interact, true);
        const ready = navigator.serviceWorker.register('./isolate.js' + revision, { scope: './' })
          .then(() => navigator.serviceWorker.ready);
        const registered = await Promise.race([ready, new Promise(resolve => {
          timer = setTimeout(() => resolve(null), 3500);
        })]);
        if (registered?.scope === new URL('./', location.href).href && !touched &&
            input.value === input.defaultValue) {
          sessionStorage.setItem(key, '1');
          location.reload();
          return;
        }
      }
    } catch {
      // A blocked service worker or disabled storage leaves serial mode usable.
    } finally {
      clearTimeout(timer);
      for (const name of events) document.removeEventListener(name, interact, true);
    }
  }
  if (!touched) run(null, randomSeed(), true);
}
start();
