import { tmblastExpandedQuery } from './tmblast.js';

let context = null;

function errorPayload(err) {
  return {
    message: err && err.message ? err.message : String(err),
    stack: err && err.stack ? err.stack : '',
  };
}

self.onmessage = (event) => {
  const data = event.data || {};
  try {
    if (data.type === 'init') {
      context = {
        records: data.records || [],
        k: data.k,
        minTm: data.minTm,
        minIdentity: data.minIdentity,
        opts: data.opts || {},
      };
      self.postMessage({ type: 'ready', workerId: data.workerId });
      return;
    }

    if (data.type !== 'search') return;
    if (!context) throw new Error('Worker was not initialized');

    const result = tmblastExpandedQuery(
      context.records,
      data.qid,
      data.exp,
      context.k,
      context.minTm,
      context.minIdentity,
      context.opts,
    );

    self.postMessage({
      type: 'result',
      jobId: data.jobId,
      queryIndex: data.queryIndex,
      expansionIndex: data.expansionIndex,
      lines: result.lines,
      rows: result.rows,
    });
  } catch (err) {
    self.postMessage({
      type: 'error',
      jobId: data.jobId,
      queryIndex: data.queryIndex,
      expansionIndex: data.expansionIndex,
      error: errorPayload(err),
    });
  }
};
