// The UI can terminate this worker even inside a native library call.
import createPrism from './prism.js';
import { limits, families, validDegree } from './polynomial.js';

const encoder = new TextEncoder();
const decoder = new TextDecoder();
let modulePromise;

function read(api, length) {
  // Memory can grow during a call. Always use the current view afterwards.
  const start = Number(api._prism_output());
  const json = decoder.decode(api.HEAPU8.subarray(start, start + length));
  const data = JSON.parse(json);
  if (data.error) throw new RangeError(data.error);
  return data;
}

self.onmessage = async ({ data }) => {
  let error = 'load';
  try {
    modulePromise ??= createPrism();
    const api = await modulePromise;
    error = 'engine';
    let c = data.coefficients;
    const { sample, seed } = data;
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
    const n = api._prism_run(bytes.length, seed);
    const elapsed = performance.now() - start;
    const result = read(api, n);
    // Present low-degree factors first without changing their multiplicities.
    result.factors.sort((a, b) => a.coefficients.length - b.coefficients.length);
    self.postMessage({ type: 'result', result, elapsed });
  } catch (e) {
    self.postMessage({ type: 'error', code: e instanceof RangeError ? e.message : error });
  }
};
