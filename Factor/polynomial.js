// Coefficients are always decimal strings, constant term first.
// No input is evaluated as code or converted to floating point.
export const limits = { degree: 4096, digits: 8192, input: 262144, terms: 8192 };

// Keep IDs in sync with the allowlist in Codes/Browser/bridge.cpp.
export const families = [
  { key: 'dense', min: 1 },
  { key: 'few', min: 6 },
  { key: 'binary', min: 6 },
  { key: 'two', min: 2 },
  { key: 'four', min: 4 },
  { key: 'repeated', min: 12, step: 6 },
  { key: 'eisen', min: 1 },
  { key: 'linear', min: 1, max: 192 },
  { key: 'sd', min: 2, max: 256, powers: true },
  { key: 'quad', min: 2, max: 512, step: 2 },
];

export function validDegree(family, d) {
  return Number.isInteger(d) && d >= family.min && d <= (family.max ?? limits.degree)
    && !(d % (family.step ?? 1)) && (!family.powers || (d & (d - 1)) === 0);
}

// A tie between consecutive powers goes up. For other families choose
// the next permitted degree unless that would exceed the upper bound.
export function fitDegree(family, requested) {
  if (!Number.isFinite(requested)) return null;
  const step = family.step ?? 1;
  const max = Math.floor((family.max ?? limits.degree) / step) * step;
  const d = Math.max(family.min, Math.min(max, requested));
  if (!family.powers) return Math.min(max, Math.ceil(d / step) * step);
  const lower = 2 ** Math.floor(Math.log2(d));
  return d - lower < 2 * lower - d ? lower : 2 * lower;
}

function fail(code) { throw new RangeError(code); }
function integer(raw) {
  if (!/^[+-]?\d+$/.test(raw)) fail('integer');
  const abs = raw.replace(/^[+-]?0*/, '') || '0';
  if (abs.length > limits.digits) fail('digits');
  return abs === '0' || raw[0] !== '-' ? abs : '-' + abs;
}

function dense(source, descending) {
  if (source.startsWith('[') && source.endsWith(']')) source = source.slice(1, -1).trim();
  if (!source || /(^|[,;])\s*([,;]|$)/.test(source)) fail('dense');
  const fields = source.split(/\s*[,;]\s*|\s+/);
  if (fields.length > limits.degree + 1) fail('degree');
  const c = fields.map(integer);
  return descending ? c.reverse() : c;
}

function sparse(source) {
  const c = [];
  let count = 0;
  function add(power, value) {
    if (++count > limits.terms) fail('terms');
    const k = Number(power);
    if (!Number.isInteger(k) || k > limits.degree || k < 0) fail('degree');
    const v = integer(value);
    c[k] = c[k] === undefined ? v : String(BigInt(c[k]) + BigInt(v));
  }
  if (source.startsWith('[')) {
    // Parse pairs as text, even when they would also be valid JSON.
    if (!source.endsWith(']')) fail('pairs');
    const pairs = source.slice(1, -1).trim();
    const re = /\[\s*(\d+)\s*,\s*([+-]?\d+)\s*\]\s*(,|$)\s*/y;
    while (re.lastIndex < pairs.length) {
      const item = re.exec(pairs);
      if (!item || (item[3] && re.lastIndex === pairs.length)) fail('pairs');
      add(item[1], item[2]);
    }
    if (!count) fail('pairs');
  } else if (source.includes(':')) {
    const pair = /(\d+)\s*:\s*([+-]?\d+)(?:\s*([,;])\s*|\s+|$)/y;
    while (pair.lastIndex < source.length) {
      const item = pair.exec(source);
      if (!item || (item[3] && pair.lastIndex === source.length)) fail('pairs');
      add(item[1], item[2]);
    }
  } else {
    const term = /\s*(?:([+-])\s*)?(?:(?:(\d+)\s*(?:\*\s*)?)?[xX](?:\s*(?:\^|\*\*)\s*(\d+))?|(\d+))/y;
    while (term.lastIndex < source.length) {
      const item = term.exec(source);
      if (!item || (count > 0 && !item[1])) fail('sparse');
      add(item[4] ? '0' : item[3] ?? '1', (item[1] ?? '') + (item[4] ?? item[2] ?? '1'));
    }
  }
  return Array.from(c, v => v === undefined ? '0' : integer(v));
}

export function parse(text, mode, descending = false) {
  if (text.length > limits.input) fail('size');
  const superscripts = '⁰¹²³⁴⁵⁶⁷⁸⁹';
  const source = text.trim().replace(/[⁰¹²³⁴⁵⁶⁷⁸⁹]+/g,
    s => '^' + Array.from(s, x => superscripts.indexOf(x)).join(''))
    .replace(/[−–﹣－]/g, '-').replace(/[×·⋅]/g, '*')
    .replace(/[０-９，：；＋［］＾ｘＸ]/g, s => String.fromCharCode(s.charCodeAt(0) - 0xfee0));
  if (!source) fail('empty');
  const c = mode === 'dense' ? dense(source, descending) : sparse(source);
  while (c.at(-1) === '0') c.pop();
  if (!c.length) fail('zero');
  if (c.join('\n').length > limits.input) fail('size');
  return c;
}

export function describe(c) {
  let max = '0', nonzero = 0;
  for (const v of c) {
    if (v === '0') continue;
    ++nonzero;
    const a = v[0] === '-' ? v.slice(1) : v;
    if (a.length > max.length || (a.length === max.length && a > max)) max = a;
  }
  const height = max === '1' ? 1 : 1 + (BigInt(max) - 1n).toString(2).length;
  return { degree: c.length - 1, height, nonzero };
}

export function polynomial(c, explicit = false) {
  const pieces = [];
  for (let k = c.length - 1; k >= 0; --k) {
    const value = c[k];
    if (value === '0') continue;
    const negative = value[0] === '-';
    const abs = negative ? value.slice(1) : value;
    const sign = pieces.length ? (negative ? ' - ' : ' + ') : (negative ? '-' : '');
    const coeff = k && abs === '1' ? '' : abs;
    pieces.push(sign + coeff + (explicit && k && coeff ? '*' : '') +
      (k ? 'x' : '') + (k > 1 ? '^' + k : ''));
  }
  return pieces.join('') || '0';
}

export function encode(c, mode, descending = false) {
  if (mode === 'sparse') return polynomial(c);
  return '[' + (descending ? [...c].reverse() : c).join(', ') + ']';
}

export function product(result) {
  const parts = [];
  if (result.content !== '1' || !result.factors.length) parts.push(result.content);
  for (const { coefficients: c, multiplicity: m } of result.factors) {
    const p = polynomial(c, true);
    parts.push((p === 'x' ? 'x' : '(' + p + ')') + (m > 1 ? '^' + m : ''));
  }
  return parts.join(' * ');
}
