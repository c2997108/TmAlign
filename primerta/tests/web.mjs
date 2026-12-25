// ウェブ版の計算エンジン (../../web/) を Node.js で動かす。test_wasm.py が使う。標準入力に仕事のリスト (JSON) を渡すと、標準出力に結果のリストを出す。
//   node web.mjs read     仕事 = 画面の入力欄に書く文字。結果は {primers, notes, groups} (../../web/queries.js の説明を参照)
//   node web.mjs search   仕事 = Primerta.search() の引数。primers は [[FASTA の見出し, 配列]]、source は base64 にしたファイルの中身、workers は Worker の数
//   node web.mjs cancel   仕事 = 同じもの。source の代わりに、いつまでも読み終わらないファイルを渡し、途中で中止する
//   node web.mjs raw      仕事 = [WebAssembly の関数の名前, 引数, input に書くバイト列]。結果は [返り値, out の中身...]
import { resolveObjectURL } from 'node:buffer';
import fs from 'node:fs';
import vm from 'node:vm';
import { Worker as Thread } from 'node:worker_threads';

/** ブラウザーの Worker の代わり */
globalThis.Worker = class {
  constructor(url) {
    this.thread = resolveObjectURL(url).text().then((code) => {
      const t = new Thread(`const { parentPort: p } = require('node:worker_threads'); globalThis.postMessage = (m) => p.postMessage(m); p.on('message', (data) => onmessage({ data })); ${code}`, { eval: true });
      t.on('message', (data) => this.onmessage({ data }));
      return t;
    });
  }
  postMessage(m) { this.thread.then((t) => t.postMessage(m)); }
  terminate() { this.thread.then((t) => t.terminate()); }
};

for (const name of ['primerta.data.js', 'primerta.js', 'queries.js']) vm.runInThisContext(fs.readFileSync(new URL(`../../web/${name}`, import.meta.url), 'utf8'), { filename: name });
const { readPrimers, search, hits, products } = globalThis.Primerta, { readQueries, primerGroups } = globalThis, mode = process.argv[2], jobs = JSON.parse(fs.readFileSync(0, 'utf8')), out = [];
const table = ({ header, line }, rows) => rows.map((r) => {
  const cells = line(r).split('\t');
  return Object.fromEntries(header.split('\t').map((name, k) => [name, cells[k]]));
});

if (mode === 'read') {
  for (const text of jobs) {
    try {
      const read = readQueries(text);
      out.push({ ...read, groups: primerGroups(read.primers) });
    } catch (e) {
      out.push({ error: `${e.name}: ${e.message}` });
    }
  }
} else if (mode !== 'raw') {
  const endless = { size: 1e7, slice: (a, b) => (b === 3 ? new Blob(['>x']) : { arrayBuffer: () => new Promise(() => {}) }) };
  for (const q of jobs) {
    const abort = new AbortController(), source = mode === 'cancel' ? endless : new Blob([Buffer.from(q.source, 'base64')]);
    if (mode === 'cancel') setTimeout(() => abort.abort(), 300);
    try {
      const primers = readPrimers(readQueries(q.primers.map(([head, seq]) => `>${head}\n${seq}\n`).join('')).primers);
      const r = await search({ ...q, primers, groups: primerGroups(primers), source }, { workers: q.workers, signal: abort.signal });
      out.push({ workers: r.workers, primers: r.primers, dimers: r.dimers, records: r.records, rows: table(hits, r.rows).map((x, k) => ({ ...x, at: r.rows[k].p })), products: table(products, r.products), notes: r.notes });
    } catch (e) {
      out.push({ error: `${e.name}: ${e.message}` });
    }
  }
} else {
  const { exports: wasm } = new WebAssembly.Instance(new WebAssembly.Module(Buffer.from(globalThis.PRIMERTA_DATA.wasm, 'base64')));
  for (const [name, args, input] of jobs) {
    if (input) {
      const p = wasm.input(input.length);
      new Uint8Array(wasm.memory.buffer, p, input.length).set(input);
    }
    const n = wasm[name](...args.map((x) => x ?? NaN));
    out.push([n, ...new Float64Array(wasm.memory.buffer, wasm.out(), { find: 4 * n, site: n, dimer: n, energy: 4 }[name] || 0)]);
  }
}
process.stdout.write(JSON.stringify(out));
