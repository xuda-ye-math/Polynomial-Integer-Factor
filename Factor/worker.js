// The UI owns this worker and can terminate it even during a native call.
import { limits, families, validDegree } from './polynomial.js?v=087e16ea';

const encoder = new TextEncoder();
const decoder = new TextDecoder();
let modulePromise;

async function load(threads) {
  const moduleUrl = new URL(threads > 1 ? './prism-mt.js' : './prism.js', import.meta.url);
  moduleUrl.search = new URL(import.meta.url).search;
  const { default: createPrism } = await import(moduleUrl.href);
  const api = await createPrism({
    prismThreads: threads,
    locateFile: name => new URL(name + moduleUrl.search, moduleUrl).href,
  });
  if (api._prism_input_capacity?.() !== limits.input || !api._prism_factor_ms ||
      (threads > 1 && !(api.HEAPU8.buffer instanceof SharedArrayBuffer))) {
    throw new Error('Incompatible Prism module');
  }
  return api;
}

function read(api, length) {
  // The shared heap can grow. Read the current view after the call and
  // give TextDecoder a private copy on engines that reject shared buffers.
  const start = Number(api._prism_output());
  const data = JSON.parse(decoder.decode(api.HEAPU8.slice(start, start + length)));
  if (data.error) throw new RangeError(data.error);
  return data;
}

self.onmessage = async ({ data }) => {
  let error = 'load';
  try {
    const { sample, seed, threads } = data;
    if (!Number.isInteger(threads) || threads < 1 || threads > 32) throw new RangeError('threads');
    modulePromise ??= load(threads);
    const api = await modulePromise;
    error = 'engine';
    let c = data.coefficients;
    if (sample) {
      const { family, degree, factorCount = 1 } = sample;
      if (!families[family] || !validDegree(families[family], degree)) throw new RangeError('degree');
      if (!Number.isInteger(factorCount) || factorCount < 1 || factorCount > degree) {
        throw new RangeError('factorCount');
      }
      c = read(api, api._prism_sample(family, degree, seed, factorCount)).coefficients;
    }
    const bytes = encoder.encode(c.join('\n'));
    if (bytes.length > limits.input) throw new RangeError(sample ? 'sampleSize' : 'size');
    api.HEAPU8.set(bytes, Number(api._prism_input()));
    self.postMessage({ type: 'running', coefficients: sample ? c : undefined });
    const start = performance.now();
    const n = api._prism_run(bytes.length, seed, threads);
    const elapsed = performance.now() - start;
    const result = read(api, n);
    if (result.threads !== threads) throw new Error('Unexpected thread limit');
    result.factors.sort((a, b) => a.coefficients.length - b.coefficients.length);
    self.postMessage({ type: 'result', result, elapsed, factorMs: api._prism_factor_ms() });
  } catch (e) {
    self.postMessage({ type: 'error', code: e instanceof RangeError && error !== 'load' ? e.message : error });
  }
};
