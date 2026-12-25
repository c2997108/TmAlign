// primerta (ミスマッチやギャップがあるプライマーの Tm とアニーリング温度の予測) を、ブラウザーで動かす。
//
// 計算は WebAssembly (primerta/wasm、primerta.data.js に入っている) で行う。ここでは FASTA を読み、仕事を小さく分けて Web Worker に配り、結果をまとめる。
//   1. 鋳型を区切り、プライマーごとに、Tm が下限以上になる部位を探す
//   2. 見つかった部位を1つずつ詳しく計算する (Tm、推奨アニーリング温度、増幅の遅れなど)
//   3. F と R の組から、産物を選ぶ
// 部位1か所ごとの値と、産物の選び方は、primerta のコマンド (python -m primerta) と同じ。部位の探し方は少し違う (primerta/wasm/src/search.rs の初めの説明を参照)。
// プライマーどうしの二量体 (プライマーダイマー) と、3本以上のプライマーからなる組は、ここにだけある。
(function () {
  'use strict';

  const DATA = globalThis.PRIMERTA_DATA;
  const { loss_cap: CAP, cycles: CYCLES, high: HIGH, low: LOW } = DATA.rules;

  const IUPAC = { A: 'A', C: 'C', G: 'G', T: 'T', R: 'AG', Y: 'CT', S: 'GC', W: 'AT', K: 'GT', M: 'AC', B: 'CGT', D: 'AGT', H: 'ACT', V: 'ACG', N: 'ACGT' };
  const COMP = { A: 'T', C: 'G', G: 'C', T: 'A', R: 'Y', Y: 'R', S: 'S', W: 'W', K: 'M', M: 'K', B: 'V', V: 'B', D: 'H', H: 'D', N: 'N' };
  const LETTERS = 'ACGNT'; // WebAssembly の中での塩基の番号

  const NEED = 8; // 部位の計算に使う、両側の塩基の数
  const PAD = 256; // 長い鋳型を区切るとき、両側に重ねる塩基の数
  const TOP = 20000; // 詳しく計算する部位の数の上限 (プライマー1本あたり)
  const PRODUCTS = 5e5; // 産物の数の上限

  // ------------------------------------------------------------------ Worker の中
  /**
   * 計算する側。ソースを文字列にして Worker へ渡すので、この関数の外にあるものは使えない。
   * post = 返事を送る関数 -> 頼みごと {type, ...} を受け取る関数
   */
  function engine(post) {
    let wasm, primers, ids, texts, need;
    const write = (x) => {
      const p = wasm.input(x.length); // メモリーが増えることがあるので、buffer はこの後で読む
      new Uint8Array(wasm.memory.buffer, p, x.length).set(x);
    };
    const read = (n) => new Float64Array(wasm.memory.buffer, wasm.out(), n).slice();
    const comp = new Uint8Array(256).map((_, c) => c);
    'ACGTRYSWKMBDHVN'.split('').forEach((c, q) => { comp[c.charCodeAt(0)] = 'TGCAYRSWMKVHDBN'.charCodeAt(q); });

    /** プライマー q の、WebAssembly の中での番号と、完全に合う鋳型での値。初めて使うときに登録する */
    function primer(q) {
      if (!ids.has(q)) {
        write(primers[q]);
        ids.set(q, { id: wasm.primer(), info: read(6) });
      }
      return ids.get(q);
    }

    const jobs = {
      async init(m) {
        wasm = (await WebAssembly.instantiate(m.wasm, {})).instance.exports;
        wasm.setup(...m.setup);
        wasm.aim(...m.aim);
        [primers, ids, texts, need] = [m.primers, new Map(), [], m.need];
      },

      /** 完全に合う鋳型での値 (WebAssembly の primer() の説明にある並び) */
      info: ({ q }) => primer(q).info,

      /** プライマーどうしの二量体。pairs = [[番号, 番号]] -> 結果 (WebAssembly の dimer() の説明にある並び) */
      dimers: ({ pairs }) => pairs.map(([a, b]) => read(wasm.dimer(primer(a).id, primer(b).id))),

      /** 部位を探す。texts = 新しい鋳型 [{seq, from, own}] (省略したら、前と同じもの) -> 部位の一覧 */
      find({ q, texts: fresh }) {
        if (fresh) {
          wasm.forget();
          texts = fresh;
          for (const t of texts) {
            write(t.seq);
            wasm.text();
          }
        }
        const { id } = primer(q), n = primers[q].length, found = read(4 * wasm.find(id)), out = { text: [], strand: [], p: [], dg: [], at: [], near: [] };
        for (let i = 0; i < found.length; i += 4) {
          const [k, side, off, dg] = found.subarray(i, i + 4), { seq, from, own } = texts[k], L = seq.length, p = side ? L - off - n : off;
          if (from + p < own[0] || from + p >= own[1]) continue; // 重ねた部分にあるものは、隣の区切りで数える
          // まわりの配列も返す。整列の表示では、両側にさらにプライマーの長さまで使うことがある
          const a = Math.max(0, p - n - need), b = Math.min(L, p + 2 * n + need), s = seq.slice(a, b);
          if (side) s.reverse().forEach((c, j) => { s[j] = comp[c]; });
          out.text.push(k);
          out.strand.push(side);
          out.p.push(from + p);
          out.dg.push(dg);
          out.at.push(side ? b - p - n : p - a);
          out.near.push(String.fromCharCode(...s));
        }
        return out;
      },

      /** 部位を計算する。items = [鋳型の文字, その中でプライマーの 5' 端が向かい合う位置] -> 結果 (site() の説明にある並び) */
      sites({ q, ta, items }) {
        const { id } = primer(q);
        return items.map(([s, at]) => {
          write(Uint8Array.from(s, (c) => c.charCodeAt(0)));
          return read(wasm.site(id, at, ta));
        });
      },
    };

    return async (m) => {
      try {
        post({ value: await jobs[m.type](m) });
      } catch (e) {
        post({ error: String((e && e.message) || e) });
      }
    };
  }

  // ------------------------------------------------------------------ Worker の用意
  const stopped = () => Object.assign(new Error('中止しました'), { name: 'AbortError' });

  /** 計算する場所を1つ作る。頼みごとは、前の返事が来てから送る。local = Worker を使わずに、この場で計算する */
  function place(local) {
    let wait = null, send, close;
    const done = (m) => {
      const w = wait;
      wait = null;
      if (w) 'error' in m ? w.fail(new Error(m.error)) : w.ok(m.value);
    };
    if (local) {
      send = engine((m) => setTimeout(done, 0, m)); // 画面が固まらないように、1つごとに間をあける
      close = () => {};
    } else {
      // ファイルを直接開いたときは、別のファイルから Worker を作れないので、文字列から作る
      const url = URL.createObjectURL(new Blob([`const run = (${engine})((m) => postMessage(m)); onmessage = (e) => run(e.data);`], { type: 'text/javascript' }));
      const w = new Worker(url);
      w.onmessage = (e) => done(e.data);
      w.onerror = (e) => {
        e.preventDefault();
        done({ error: e.message || 'Web Worker を使えません' });
      };
      send = (m) => w.postMessage(m);
      close = () => {
        w.terminate();
        URL.revokeObjectURL(url);
      };
    }
    return {
      ask: (type, m = {}) => new Promise((ok, fail) => {
        wait = { ok, fail };
        send({ type, ...m });
      }),
      close() {
        close();
        if (wait) wait.fail(stopped());
        wait = null;
      },
    };
  }

  let bytes = null;
  /** WebAssembly の中身 */
  function wasmBytes() {
    if (!bytes) bytes = Uint8Array.from(atob(DATA.wasm), (c) => c.charCodeAt(0));
    if (typeof WebAssembly === 'undefined' || !WebAssembly.validate(bytes)) {
      throw new Error('このブラウザーは、新しい計算エンジンに必要な機能 (WebAssembly SIMD) に対応していません。Chrome / Edge 96、Firefox 89、Safari 16.4 以降を使うか、計算エンジンで「従来エンジン」を選んでください');
    }
    return bytes;
  }

  // ------------------------------------------------------------------ 入力
  /** 空白とギャップ記号を除き、大文字の DNA にする。全角の文字は半角として読む。使えない文字があれば Error */
  function clean(seq) {
    const s = seq.replace(/[！-～]/g, (c) => String.fromCharCode(c.charCodeAt(0) - 0xfee0)).replace(/[\s\p{Cf}.-]/gu, '').toUpperCase().replace(/U/g, 'T'); // \p{Cf} = 目に見えない文字
    const bad = [...new Set(s)].filter((c) => !(c in IUPAC)).sort();
    if (bad.length) {
      throw new Error(`使えない文字があります: ${bad.join('')} ${bad.join('') === 'I' ? '(イノシンは未対応です。N に替えると計算できますが、Tm は高めに出ます)' : '(修飾塩基は未対応)'}`);
    }
    return s;
  }

  /** readQueries() の primers の配列を、計算に使える形にする -> [{id, name, group, role, seq, rna (U があったか)}]。使えないものがあれば、まとめて Error にする */
  function readPrimers(queries) {
    const bad = [], out = [];
    for (const { seq: raw, ...query } of queries) {
      try {
        const seq = clean(raw);
        if (seq.length < 6 || seq.length > 80) throw new Error(`プライマーの長さは 6〜80 塩基にしてください (${seq.length} 塩基)${seq.length > 80 ? '。アダプターなどの尾部は除いてください' : ''}`);
        out.push({ ...query, seq, rna: /[uＵｕ]/i.test(raw) });
      } catch (e) {
        bad.push(`${query.id}: ${e.message}`);
      }
    }
    if (bad.length) throw new Error(bad.join('\n'));
    return out;
  }

  /** 溶液の条件 {preset, mono, mg, dntp (mM), primer (uM), dmso (%), tailed} -> setup() に渡す値 */
  function settings(c) {
    const p = DATA.presets[c.preset], r = p.ta_count_rule || {}, num = (x) => (x === undefined ? NaN : x);
    for (const [k, name] of [['mono', '1価イオン'], ['mg', 'Mg2+'], ['dntp', 'dNTP'], ['primer', 'プライマー'], ['dmso', 'DMSO']]) {
      if (!(c[k] >= 0)) throw new Error(`${name}の濃度は 0 以上の数にしてください`);
    }
    if (!(c.mono > 0 || c.mg > 0)) throw new Error('塩の濃度が 0 です');
    if (!(c.primer > 0)) throw new Error('プライマーの濃度は 0 より大きくしてください');
    if (c.ta !== null && !(c.ta > 0 && c.ta < 100)) throw new Error('アニーリング温度は 0 から 100 の間で指定してください (単位は °C)');
    return [c.mono / 1e3, c.mg / 1e3, c.dntp / 1e3, c.primer / 1e6, 0.7 * c.dmso, num(p.ta_offset_C), num(p.ta_limit_C), num(p.ta_fixed_C), num(r.above), num(r.high), num(r.low),
      p.proofreading ? 1 : 0, c.tailed ? 1 : 0];
  }

  /** 単位の間違いなどで、ふつうの PCR から大きく外れた値への注意 */
  function unusual(c) {
    const out = [];
    for (const [k, name, unit, low, high] of [['mono', '1価イオン', 'mM', 1, 1100], ['mg', 'Mg2+', 'mM', 0.1, 20], ['dntp', 'dNTP の合計', 'mM', 0.01, 10],
      ['primer', 'プライマー', 'µM', 0.01, 5], ['dmso', 'DMSO', '%', 0.1, 20], ['ta', 'アニーリング温度', '°C', 20, 85]]) {
      if (c[k] && !(c[k] >= low && c[k] <= high)) out.push(`${name} ${c[k]} ${unit} は、ふつうの PCR よりかなり${c[k] > high ? '大きい' : '小さい'}値です`);
    }
    return out;
  }

  // ------------------------------------------------------------------ FASTA
  // 文字の種類: 0 = 読み飛ばす (空白、数字、改行)、1 = ギャップ記号、2 = U、3 = >。ほかは大文字にした文字
  const KIND = new Uint8Array(256).map((_, c) => (c <= 32 || (c >= 48 && c <= 57) ? 0 : c >= 97 && c <= 122 ? c - 32 : c));
  for (const [c, kind] of [['-', 1], ['.', 1], ['U', 2], ['u', 2], ['>', 3]]) KIND[c.charCodeAt(0)] = kind;
  for (const c of new TextEncoder().encode('\u00a0\u3000\u200b\ufeff')) KIND[c] = 0; // ウェブページや文書から写したときに混ざる、目に見えない文字
  const BASE = new Uint8Array(256);
  for (const c in IUPAC) BASE[c.charCodeAt(0)] = 1;
  const isNewline = (c) => c === 10 || c === 13;
  /** b の i 番目より前にある、読み飛ばさない文字か改行。なければ last */
  const before = (b, i, last) => {
    while (i && !KIND[b[i - 1]] && !isNewline(b[i - 1])) i--;
    return i ? b[i - 1] : last;
  };

  /** b の st.i 番目から、配列の文字を buf の st.n 番目に写す。> か、どちらかの終わりで止まる */
  function copy(b, buf, st) {
    let { i, n } = st;
    for (; i < b.length && n < buf.length; i++) {
      const c = KIND[b[i]];
      if (c > 3) buf[n++] = c;
      else if (c === 3) break;
      else if (c === 2) {
        buf[n++] = 84;
        st.rna = true;
      } else if (c === 1) st.gap = true;
    }
    [st.i, st.n] = [i, n];
  }

  /** 文字のバイト列 (終わりが文字の途中でもよい) -> 文字列。UTF-8 でなければ、Shift_JIS (日本語 Windows) として読む */
  function decode(b) {
    try {
      return new TextDecoder('utf-8', { fatal: true }).decode(b, { stream: true });
    } catch (e) {
      return new TextDecoder('shift_jis').decode(b);
    }
  }

  /** ファイルか文字列 -> 読むもの (Blob)。先頭の目印 (BOM) は除き、UTF-16 は UTF-8 に直す */
  async function plain(source) {
    const file = typeof source === 'string' ? new Blob([source]) : source;
    const mark = [...new Uint8Array(await file.slice(0, 3).arrayBuffer())].map((c) => c.toString(16)).join(' ');
    if (mark.startsWith('1f 8b')) throw new Error('圧縮されたファイル (.gz) は読めません。展開してから選んでください');
    if (/^(ff fe|fe ff)/.test(mark)) return new Blob([new TextDecoder(mark.startsWith('ff') ? 'utf-16le' : 'utf-16be').decode(await file.arrayBuffer())]);
    return mark === 'ef bb bf' ? file.slice(3) : file;
  }

  /** 小さいファイルの全体を、文字列で返す */
  const readText = async (file) => decode(await (await plain(file)).arrayBuffer());

  /**
   * FASTA を読みながら、部位を探す仕事の単位に分けて、順に返す。長い配列は区切り (両側に PAD ずつ重ねる)、短い配列はまとめる。
   * 区切り方は file の大きさだけで決まるので、Worker の数が違っても結果は同じになる。> がなければ、全体を1本の配列とみなす。
   * -> {texts: [{rec (配列の番号), seq, from (seq の始まりの位置), own (受け持つ範囲)}], share (全体のうちの割合)}
   * records に [{name, length}] を、notes に気づいたことを入れる
   */
  async function* batches(file, records, notes) {
    const core = Math.min(2e5, Math.max(5e4, Math.ceil(file.size / 16))), buf = new Uint8Array(core + 2 * PAD), st = { i: 0, n: 0 };
    let rec = null, raw = false, from = 0, own = 0, head = null, past = 0, last = 10; // past = 前のかたまりまでの長さ、last = その最後の文字
    let texts = [], bases = 0, told = 0;
    const ready = [], skipped = [], count = { gap: 0, rna: 0 };

    const flush = () => {
      if (!texts.length) return;
      const now = past + st.i;
      ready.push({ texts, share: (now - told) / Math.max(1, file.size) });
      [texts, bases, told] = [[], 0, now];
    };
    /** buf にたまった分を、1つの区切りとして出す。end = 配列の終わりまである */
    const cut = (end) => {
      const n = st.n;
      if (!from || raw) {
        let ok = 0, blank = 0; // blank = X と ? (隠した所や、読めていない所)
        for (let k = 0; k < n; k++) {
          ok += BASE[buf[k]];
          blank += buf[k] === 88 || buf[k] === 63 ? 1 : 0;
        }
        rec.dna = ok + blank >= 0.9 * n;
        if (raw && ok < n) {
          // 題名の行などが混ざっていると、位置がずれる
          const odd = String.fromCharCode(...new Set(buf.subarray(0, n).filter((c) => !BASE[c] && c < 127)));
          throw new Error(`見出し (> で始まる行) がないので、全体を1本の配列として読みましたが、塩基ではない文字があります${odd && ` (${odd})`}。FASTA 形式にするか、塩基だけにしてください`);
        }
      }
      if (rec.dna && n) {
        texts.push({ rec: records.length - 1, seq: buf.slice(0, n), from, own: [own, end ? Infinity : from + n - PAD] });
        bases += n;
      }
      if (!end) {
        own = from + n - PAD;
        buf.copyWithin(0, n - 2 * PAD, n);
        from += n - 2 * PAD;
        st.n = 2 * PAD;
      }
      if (bases >= core || texts.length >= 2000) flush();
    };
    const start = (name) => {
      rec = { name, length: 0, dna: true };
      records.push(rec);
      [from, own, st.n, st.gap, st.rna] = [0, -Infinity, 0, false, false];
    };
    const finish = () => {
      if (!rec) return;
      rec.length = from + st.n;
      cut(true);
      if (!rec.dna) skipped.push(rec.name);
      count.gap += st.gap ? 1 : 0;
      count.rna += st.rna && rec.dna ? 1 : 0;
      rec = null;
    };

    for (let a = 0; a < file.size; a += 8e6) {
      const b = new Uint8Array(await file.slice(a, a + 8e6).arrayBuffer());
      st.i = 0;
      while (st.i < b.length) {
        if (head) {
          // 見出しの行。行の終わりまで読む
          let k = st.i;
          while (k < b.length && !isNewline(b[k])) k++;
          head.push(...b.subarray(st.i, Math.min(k, st.i + 1000 - head.length))); // 名前は初めにあるので、長い見出しは途中まで
          st.i = k;
          if (k < b.length) {
            start(decode(Uint8Array.from(head)).split(/\s+/).find((x) => x) || '?');
            head = null;
          }
        } else if (b[st.i] === 62 && isNewline(before(b, st.i, last))) {
          if (raw) throw new Error('FASTA ではないようです (最初の行が > で始まっていません)');
          finish();
          head = [];
          st.i++;
        } else if (!rec) {
          // 最初の見出しの前。空白でない文字があれば、見出しのない1本の配列
          if (!KIND[b[st.i]]) st.i++;
          else {
            raw = true;
            start('genome1');
          }
        } else if (b[st.i] === 62) {
          buf[st.n++] = 62; // 行の途中の > は、使えない文字として数える
          st.i++;
        } else {
          copy(b, buf, st);
        }
        if (st.n === buf.length) cut(false);
      }
      while (ready.length) yield ready.shift();
      past += b.length;
      last = before(b, b.length, last);
    }
    st.i = 0;
    if (head) start(decode(Uint8Array.from(head)).split(/\s+/).find((x) => x) || '?');
    finish();
    flush();
    while (ready.length) yield ready.shift();

    if (!records.length) throw new Error('鋳型の配列がありません');
    if (skipped.length === records.length) throw new Error(`鋳型が、DNA の配列ではないようです (${skipped.slice(0, 3).join(', ')})`);
    if (skipped.length) notes.push(`DNA の配列ではないようなので、${skipped.length} 本を飛ばしました: ${skipped.slice(0, 5).join(', ')}${skipped.length > 5 ? ' など' : ''}`);
    if (count.gap) notes.push(`${count.gap} 本の鋳型から、ギャップ記号 (- と .) を除きました。位置は、除いたあとの配列で数えています`);
    if (count.rna) notes.push(`${count.rna} 本の鋳型に U があります。T と読み、DNA どうしの結合として計算しました`);
  }

  // ------------------------------------------------------------------ 結果をまとめる
  const LEVEL = { high: '高い', mid: '中間', low: '低い' };
  const level = (delay) => (delay <= HIGH ? 'high' : delay <= LOW ? 'mid' : 'low');
  /** 2サイクル目以降の遅れ。loss = 産物を1回写し取るときの損の、2本の和 */
  const cycleLoss = (loss) => Math.min(CYCLES * (Math.LN2 / Math.log1p(2 ** (-0.5 * loss)) - 1), CAP);
  const revcomp = (s) => [...s].reverse().map((c) => COMP[c] || c).join('');

  /** 部位の計算結果 v (site() の説明にある並び) と、その部位 h から、出力の1行を作る */
  function makeRow(p, k, h, v, record) {
    const n = p.seq.length, P = Array.from(v.subarray(18, 18 + n), (c) => LETTERS[c]).join(''), pairs = v.subarray(18 + n);
    const shift = h.at - Math.max(0, h.at - NEED), first = Math.max(0, h.at - NEED), T = (j) => h.near[first + j] || '-';
    // 整列。塩基対の間のずれは、右側をギャップにする
    let q = '', t = '', mid = '';
    const put = (a, b, pair = ' ') => {
      q += a;
      t += b;
      mid += pair;
    };
    const [i0, k0] = pairs, i1 = pairs[pairs.length - 2], k1 = pairs[pairs.length - 1];
    for (let i = 0; i < i0; i++) put(P[i], T(k0 - i0 + i));
    for (let x = 0; x < pairs.length; x += 2) {
      const [i, j, i2, j2] = [pairs[x], pairs[x + 1], x + 2 < pairs.length ? pairs[x + 2] : 0, pairs[x + 3]];
      put(P[i], T(j), '|');
      for (let a = 1; a < Math.max(i2 - i, j2 - j); a++) put(i + a < i2 ? P[i + a] : '-', j + a < j2 ? T(j + a) : '-');
    }
    for (let i = i1 + 1; i < n; i++) put(P[i], T(k1 + i - i1));

    // プライマーの両端が向かい合う位置。minus 鎖では、いったんその鎖の 5' 端から数える
    const minus = h.strand === 1, L = record.length, at = (minus ? L - h.p - n : h.p) - shift, lo = at + k0 - i0, hi = at + k1 + n - 1 - i1, a = Math.max(0, lo), b = Math.min(L - 1, hi);
    let ambiguous = 0;
    for (let j = Math.max(k0 - i0, shift - 6); j <= Math.min(k1 + n - 1 - i1, shift + n + 5); j++) ambiguous += first + j >= 0 && first + j < h.near.length && !'ACGT'.includes(h.near[first + j]) ? 1 : 0;
    const [tm, tmSd, dtmSd, tmPerfect, ta, dG, bound, , delayBind, delayExt, delayCycle, taMax, taRec, siteFold, own, mismatch, gap, from3] = v;
    const delay = Math.min(delayBind + delayExt + delayCycle, CAP);
    return {
      q: k, qid: p.id, exp: P, rec: h.rec, name: record.name, tm, start: (minus ? L - 1 - b : a) + 1, end: (minus ? L - 1 - a : b) + 1, strand: minus ? '-' : '+',
      ident: (100 * pairs.length) / 2 / q.length, qalign: minus ? revcomp(q) : q, dbalign: minus ? revcomp(t) : t, mid: minus ? [...mid].reverse().join('') : mid,
      tmSd, dtmSd, tmPerfect, ta, dG, bound, delayBind, delayExt, delayCycle, delay, level: level(delay), taMax, taRec, siteFold, own, mismatch, gap, from3, ambiguous,
      missing: Math.max(0, -lo) + Math.max(0, hi - (L - 1)), p: h.p, hi, known: p.known,
    };
  }

  /**
   * 結合の強い順に並んだ行から、同じ鎖のもっと強い部位と半分より多く重なるものを除く。1つの区切りの中では、探すときに除いてあるので、
   * ここで除かれるのは、長い繰り返し配列が区切りの境目をまたぐときだけ
   */
  function apart(rows) {
    const kept = new Map();
    return rows.filter((r) => {
      const key = r.rec + r.strand, half = (r.exp.length - 1) >> 1, near = kept.get(key) || new Set();
      for (let d = -half; d <= half; d++) if (near.has(r.hi + d)) return false;
      kept.set(key, near.add(r.hi));
      return true;
    });
  }

  // 出力の列。初めの10列は、従来エンジンと同じ
  const f = (x, d = 2) => (Number.isFinite(x) ? x.toFixed(d) : 'NA');
  const pos = (x, d = 1) => (x > 0 ? f(x, d) : 'NA'); // 0 °C 未満は意味のある値ではない
  const COLUMNS = [
    ['query_id', (r) => r.qid], ['expanded_query', (r) => r.exp], ['Tm', (r) => pos(r.tm, 2)], ['contig', (r) => r.name], ['start', (r) => r.start], ['end', (r) => r.end], ['strand', (r) => r.strand],
    ['identity', (r) => r.ident.toFixed(1)], ['query_align', (r) => r.qalign], ['db_align', (r) => r.dbalign],
    ['Tm_sd', (r) => (r.tm > 0 ? f(r.tmSd) : 'NA')], ['Tm_perfect', (r) => f(r.tmPerfect)], ['dTm', (r) => (r.tm > 0 ? f(r.tm - r.tmPerfect) : 'NA')], ['dTm_sd', (r) => (r.tm > 0 ? f(r.dtmSd) : 'NA')], ['Ta_rec', (r) => pos(r.taRec)], ['Ta_max', (r) => pos(r.taMax)],
    ['Ta', (r) => (r.known ? f(r.ta, 1) : 'NA')], ['dG_Ta', (r) => (r.known ? f(r.dG) : 'NA')], ['bound', (r) => (r.known ? String(Number(r.bound.toPrecision(4))) : 'NA')],
    ['delay_cycles', (r) => (r.known ? f(r.delay, 1) : 'NA')], ['delay_3end', (r) => (r.known ? f(r.delayExt, 1) : 'NA')], ['site_fold', (r) => (r.known ? f(r.siteFold) : 'NA')], ['level', (r) => (r.known ? r.level : 'NA')],
    ['mismatch', (r) => r.mismatch], ['gap', (r) => r.gap], ['defect_from_3end', (r) => r.from3], ['ambiguous', (r) => r.ambiguous], ['missing', (r) => r.missing],
  ];
  const PRODUCT_COLUMNS = [
    ['pair', (x) => x.pairId], ['contig', (x) => x.name], ['start', (x) => x.start], ['end', (x) => x.end], ['product', (x) => x.length],
    ['Ta_rec_pair', (x) => pos(x.taRec)], ['Ta_max_pair', (x) => pos(x.taMax)], ['Ta', (x) => f(x.ta, 1)], ['delay_pair', (x) => f(x.delay, 1)], ['level_pair', (x) => x.level],
    ...['F', 'R'].flatMap((k) => [['id', (r) => r.qid], ['start', (r) => r.start], ['end', (r) => r.end], ['strand', (r) => r.strand], ['Tm', (r) => pos(r.tm, 2)], ['identity', (r) => r.ident.toFixed(1)]]
      .map(([name, get]) => [`${k}_${name}`, (x) => get(k === 'F' ? x.fHit : x.rHit)])),
  ];
  const table = (columns) => ({ header: columns.map((c) => c[0]).join('\t'), line: (r) => columns.map((c) => c[1](r)).join('\t') });

  /**
   * 1本の鋳型の中で、向かい合う F と R の組のうち、増幅の遅れが最も小さいもの。差が 0.5 サイクル以内なら弱い方の Tm が高いもの、
   * それも 1 C 以内の差なら産物の短いものを選ぶ。なければ null
   */
  function bestProduct(fs, rs, max) {
    const sides = [[fs, rs], [rs, fs]].map(([a, b]) => [a.filter((x) => x.strand === '+'), b.filter((x) => x.strand === '-').sort((x, y) => x.end - y.end)]);
    /** 向かい合う組を、1つずつ visit(左の部位, 右の部位, 遅れ, 弱い方の Tm) に渡す。とても多いことがあるので、ためておかない */
    const each = (visit) => {
      for (const [plus, minus] of sides) {
        for (const x of plus) {
          let lo = 0, hi = minus.length;
          while (lo < hi) {
            const m = (lo + hi) >> 1;
            if (minus[m].end < x.end) lo = m + 1;
            else hi = m;
          }
          for (; lo < minus.length && minus[lo].end - x.start < max; lo++) {
            const y = minus[lo];
            if (x.start <= y.start) visit(x, y, Math.min(x.delayBind + x.delayExt + y.delayBind + y.delayExt + cycleLoss(x.own + y.own), CAP), Math.min(x.tm, y.tm));
          }
        }
      }
    };
    let least = Infinity, top = -Infinity, best = null;
    each((x, y, delay) => { least = Math.min(least, delay); });
    each((x, y, delay, tm) => { if (delay <= least + 0.5) top = Math.max(top, tm); });
    each((x, y, delay, tm) => {
      const length = y.end - x.start + 1;
      if (delay > least + 0.5 || tm < top - 1 || (best && best.length <= length)) return;
      const [fHit, rHit] = x.q === fs[0].q ? [x, y] : [y, x];
      best = { start: x.start, end: y.end, length, fHit, rHit, leftHit: x, rightHit: y, minTm: tm, delay };
    });
    return best;
  }

  const degrees = (t) => (t > 0 ? `${t.toFixed(1)} °C` : '0 °C 未満');

  // 二量体のできやすさ。目安は primerta/README.md の「プライマーダイマー」を参照
  const DIMER = { high: '高い', mid: '中程度', low: '低い' };
  const RANK = { high: 0, mid: 1, low: 2 };
  /**
   * d = {end (どちらかの 3' 末端の塩基が対合した構造だけの dG), all (全体の dG), tm}、ta = 評価するアニーリング温度 -> [度合い, 3' 末端の値で決まったか]。
   * 0 °C 以下の推奨温度やダイマーの Tm には意味がないので、dG だけで決める。表示と食い違わないように、丸めた値で決める
   */
  function dimerLevel(d, ta) {
    const [end, all, tm, limit] = [d.end, d.all, d.tm, ta > 0 ? Math.max(ta - 10, 0) : Infinity].map((x) => Number(x.toFixed(1)));
    if (end <= -9) return ['high', true];
    if (tm > limit) return ['high', false];
    if (end <= -5) return ['mid', true];
    return [all <= -9 ? 'mid' : 'low', false];
  }

  /** 二量体の構造 -> 3行の文字。上は a (5'→3')、下は b (3'→5')。pairs = [a の番号, b の番号, ...] */
  function drawDimer(a, b, pairs) {
    const back = [...b].reverse().join(''), at = [];
    for (let x = 0; x < pairs.length; x += 2) at.push([pairs[x], b.length - 1 - pairs[x + 1]]);
    const [i0, k0] = at[0], left = Math.max(i0, k0);
    let [top, mid, bottom] = [a.slice(0, i0), '', back.slice(0, k0)];
    at.forEach(([i, k], x) => {
      const [i2, k2] = at[x + 1] || [], size = i2 === undefined ? 0 : Math.max(i2 - i, k2 - k);
      top += a.slice(i, i2).padEnd(size, '-');
      mid += '|'.padEnd(size);
      bottom += back.slice(k, k2).padEnd(size, '-');
    });
    return [`${' '.repeat(left - i0)}5'-${top}-3'`, ' '.repeat(left + 3) + mid, `${' '.repeat(left - k0)}3'-${bottom}-5'`];
  }

  const kcal = (x) => (Number.isFinite(x) ? x.toFixed(1) : 'なし');

  /**
   * p の二量体 list = [{other (相手のプライマー), end, all, tm, level, pairs}] -> 表に書くこと [{text, level, shape (3行の文字か null)}]。
   * 同じ組の相手とのものは、いつも書く (低い相手が2本以上なら、まとめる)。同じプライマーの2本どうしのもの (セルフダイマー) は、低くないときだけ書く
   */
  function dimerNotes(p, list) {
    const values = (end, all) => `3' 末端 ${kcal(end)}、全体 ${kcal(all)} kcal/mol`;
    const one = (name, d) => ({ text: `${name}: ${DIMER[d.level]} (${values(d.end, d.all)}${d.level !== 'low' && d.tm > 0 ? `、Tm ${d.tm.toFixed(1)} °C` : ''})`, level: d.level, shape: d.pairs && drawDimer(p.seq, d.other.seq, d.pairs) });
    const rest = list.filter((d) => d.other !== p).sort((x, y) => RANK[x.level] - RANK[y.level] || x.end - y.end || x.all - y.all), strong = rest.filter((d) => d.level !== 'low'), weak = rest.slice(strong.length);
    const out = strong.slice(0, 5).map((d) => one(`${d.other.id} とのプライマーダイマー`, d));
    if (strong.length > 5) out.push({ text: `ほかの ${strong.length - 5} 本とのプライマーダイマーも、${DIMER.mid}以上です`, level: strong[5].level, shape: null });
    if (weak.length === 1) out.push(one(`${weak[0].other.id} とのプライマーダイマー`, weak[0]));
    else if (weak.length) {
      const [end, all] = ['end', 'all'].map((key) => weak.reduce((m, d) => Math.min(m, d[key]), Infinity));
      out.push({ text: `${strong.length ? '残りの' : '同じ組の'} ${weak.length} 本とのプライマーダイマー: どれも${DIMER.low} (最も強いもので ${values(end, all)})`, level: 'low', shape: null });
    }
    return [...out, ...list.filter((d) => d.other === p && d.level !== 'low').map((d) => one('セルフダイマー', d))];
  }

  /** プライマーについての注意 */
  function primerNotes(p) {
    const out = p.rna ? ['U を T と読み、DNA のプライマーとして計算しました'] : [], mixed = p.variants > 1, even = mixed ? '混合塩基のうち最も弱い配列に合う鋳型では' : '完全に合う鋳型でも';
    if (p.standardTa <= 0) out.push(`推奨アニーリング温度が 0 °C 未満になりました。意味のある値ではありません${p.ta > 0 ? '' : '。その温度で評価した増幅の遅れや見込みも使えません (実際に使う温度を Ta に入力してください)'}`);
    if (p.ta > p.taMax - 1) out.push(`${degrees(p.ta)} は、このプライマー${mixed ? 'の混合塩基のうち、弱い配列' : ''}に${p.ta > p.taMax ? 'は高すぎます' : 'とって上限に近い温度です'}。${even}、${p.taMax > 0 ? `${degrees(p.taMax)} より高いと` : 'どの温度でも'}増幅が遅れます`);
    else if (p.standardTa > 0 && p.ruleTa > p.standardTa) out.push(`標準の決め方では ${degrees(p.ruleTa)} ですが、${even} ${degrees(p.taMax)} より高いと増幅が遅れる計算なので、1 °C の余裕をとって ${degrees(p.standardTa)} に下げました`);
    if (p.hi - p.lo >= 20) out.push(`混合塩基が多く、配列によって Tm が大きく違います。推奨温度は最も弱い配列に合わせた値なので、ほかの多くの配列には低すぎます`);
    if (p.hairpin > Math.max(p.standardTa - 10, 0)) out.push(`ヘアピンが安定です (Tm ${degrees(p.hairpin)})`);
    if (p.seq.length > 35) out.push(`${p.seq.length} 塩基あります。アダプターなどの尾部が入っているなら、鋳型に合う部分だけを入力して「5' 側に尾部が付く」を選んでください`);
    return out;
  }

  // ------------------------------------------------------------------ 検索
  /** todo の仕事を、places が手分けする。1つずつ取り出して work(場所, 仕事) */
  const share = (places, todo, work) => Promise.all(places.map(async (w) => {
    while (todo.length) await work(w, todo.shift());
  }));

  /**
   * 部位を探して計算する。
   * query = {primers: readPrimers() の結果, groups: primerGroups() の結果, source: File か文字列, cond: settings() の説明を参照。ta は null なら推奨値,
   *          minTm (C), minId (%), maxProduct (bp)}
   * opt = {progress(説明), signal (AbortSignal), workers (Worker の数。0 = 使わない)}
   */
  async function search(query, { progress = () => {}, signal, workers } = {}) {
    const { cond, minTm, minId, maxProduct } = query, groups = query.groups.filter((g) => g.pairs.length), setup = settings(cond), notes = unusual(cond), wasm = wasmBytes();
    if (!(minTm >= 0 && minTm <= 100)) throw new Error('min Tm は 0 から 100 の間で指定してください (単位は °C)');
    if (!(minId >= 0 && minId <= 100)) throw new Error('min identity は 0 から 100 の間で指定してください (単位は %)');
    if (!(maxProduct >= 1 && maxProduct <= 1e5)) throw new Error('最大の産物長は 1 から 100,000 bp の間で指定してください');
    const over = (p, get) => [...p.seq].map((c) => IUPAC[c].length).reduce(get, 1);
    const primers = query.primers.map((p) => ({ ...p, variants: over(p, (m, x) => m * x), wide: over(p, (m, x) => m + x * x) }));
    const init = { wasm, setup, aim: [minTm, minId / 100], need: NEED, primers: primers.map((p) => Uint8Array.from(p.seq, (c) => [...IUPAC[c]].reduce((m, x) => m | (1 << 'ACGT'.indexOf(x)), 0))) };
    // 二量体を調べる相手: 自分と、同じ組のすべてのプライマー (F か R しかない組でも、組の名前が書かれていれば)
    const dimers = primers.map((p) => ({ p, other: p }));
    for (const g of query.groups.filter((x) => x.named || x.pairs.length)) {
      const all = [...g.F, ...g.R].map((k) => primers[k]);
      all.forEach((p, i) => { for (let j = i + 1; j < all.length; j++) dimers.push({ p, other: all[j] }); });
    }
    const cost = ({ p, other }) => ((p.wide * other.wide) / 400) ** 1.25; // かかる時間の目安。混合塩基のない 20 塩基どうしで 1 (約 0.2 ミリ秒)
    let places = [], cancel;
    const stop = () => places.forEach((w) => w.close());
    const check = () => {
      if (signal && signal.aborted) throw stopped();
    };
    // 長い計算の途中で、ときどき画面に順番をゆずる。setTimeout は、ほかのタブを見ている間はとても遅くなるので、使わない
    let turn = performance.now();
    const pause = async (message) => {
      if (performance.now() - turn < 100) return;
      progress(message());
      await new Promise((ok) => {
        const { port1, port2 } = new MessageChannel();
        port1.onmessage = () => {
          port1.close();
          ok();
        };
        port2.postMessage(0);
      });
      check();
      turn = performance.now();
    };
    // 中止したら失敗する約束。ファイルを読むのを待つ間に中止できるように、一緒に待つ
    const aborted = new Promise((_, fail) => {
      cancel = () => {
        stop();
        fail(stopped());
      };
    });
    aborted.catch(() => {});
    if (signal) signal.addEventListener('abort', cancel);
    try {
      progress('準備しています…');
      check();
      const file = await Promise.race([plain(query.source), aborted]);
      const count = workers ?? Math.max(1, Math.min(32, (typeof navigator !== 'undefined' && navigator.hardwareConcurrency) || 4, Math.ceil((file.size * primers.length) / 5000 + dimers.reduce((m, d) => m + cost(d), 0) / 50)));
      const open = (local, n) => {
        places = Array.from({ length: n }, () => place(local));
        return Promise.all(places.map((w) => w.ask('init', init)));
      };
      let local = !count || typeof Worker === 'undefined';
      try {
        await open(local, count || 1);
      } catch (e) {
        check();
        if (local) throw e;
        stop();
        console.warn('Web Worker を使えないので、画面と同じ場所で計算します', e);
        local = true;
        await open(true, 1);
      }

      // プライマーごとの値と、評価する温度
      await share(places, primers.map((_, k) => k), async (w, k) => {
        const [lo, hi, ruleTa, taMax, standardTa, hairpin] = await w.ask('info', { q: k });
        Object.assign(primers[k], { lo, hi, ruleTa, taMax, standardTa, hairpin, ta: cond.ta ?? standardTa });
      });
      if (cond.ta === null) {
        for (const { F, R } of groups) {
          // 同じ組は、最も低いものに合わせて、同じ温度で使う。推奨温度が求まらないプライマー (NNNNNN など) は、ほかにあれば除いて決める
          const all = [...F, ...R].map((k) => primers[k]), sure = all.filter((p) => Number.isFinite(p.standardTa));
          const ta = (sure.length ? sure : all).reduce((m, p) => Math.min(m, p.standardTa), Infinity);
          for (const p of all) p.ta = ta;
        }
      }
      for (const p of primers) p.known = Number.isFinite(p.ta); // 塩基対をほとんど作れないプライマーでは、推奨温度が求まらない

      // プライマーどうしの二量体
      progress('プライマーダイマーを調べています…');
      const sets = [];
      for (const d of [...dimers].sort((x, y) => cost(y) - cost(x))) {
        if (!sets.length || sets[sets.length - 1].length * cost(d) >= 32) sets.push([]);
        sets[sets.length - 1].push(d);
      }
      if (cond.tailed) notes.push("プライマーダイマーは、入力した部分だけで調べました。5' 側の尾部が関わるダイマーは出ません");
      const number = new Map(primers.map((p, k) => [p, k]));
      await share(places, sets, async (w, set) => {
        const v = await w.ask('dimers', { pairs: set.map(({ p, other }) => [number.get(p), number.get(other)]) });
        set.forEach((d, j) => {
          const [end, all, tm, n] = v[j];
          Object.assign(d, { end, all, tm });
          const [level, byEnd] = dimerLevel(d, Math.min(d.p.ta, d.other.ta));
          // 図にする構造: 度合いが 3' 末端の値で決まったなら、3' 末端が対合したものの中で最も安定なもの。そうでなければ、全体で最も安定なもの
          Object.assign(d, { level, pairs: level === 'low' ? null : byEnd ? v[j].slice(4, 4 + 2 * n) : v[j].slice(4 + 2 * n) });
        });
      });

      // 1. 部位を探す。Worker は、受け取った区切りを全部のプライマーで調べてから、次の区切りへ進む。なくなったら、残りの多い区切りを手伝う
      const records = [], hits = primers.map(() => ({ list: [], found: 0 })), rest = new Set(), source = batches(file, records, notes);
      const order = primers.map((_, k) => k).sort((a, b) => primers[a].hi - primers[b].hi); // 後ろから取る。Tm の高いものほど、時間がかかる
      const strong = (list) => list.sort((a, b) => a.dg - b.dg || a.rec - b.rec || a.p - b.p || a.strand - b.strand).slice(0, TOP);
      let done = 0;
      const next = async (b) => {
        if (!b || !b.left.length) {
          const x = await Promise.race([source.next(), aborted]);
          if (x.done) b = [...rest].reduce((m, y) => (m && m.left.length >= y.left.length ? m : y), null);
          else rest.add((b = { ...x.value, left: [...order] }));
        }
        if (!b) return [];
        const k = b.left.pop();
        if (!b.left.length) rest.delete(b);
        return [b, k];
      };
      progress('部位を探しています…');
      await Promise.all(places.map(async (w) => {
        for (let [b, k] = await next(null), had = null; b; had = b, [b, k] = await next(b)) {
          const r = await w.ask('find', { q: k, texts: b === had ? undefined : b.texts }), x = hits[k];
          for (let j = 0; j < r.p.length; j++) x.list.push({ rec: b.texts[r.text[j]].rec, strand: r.strand[j], p: r.p[j], dg: r.dg[j], at: r.at[j], near: r.near[j] });
          x.found += r.p.length;
          if (x.list.length > 2 * TOP) x.list = strong(x.list);
          done += b.share / primers.length;
          progress(`部位を探しています… ${Math.min(99, Math.floor(100 * done))} %`);
        }
      }));

      // 2. 部位を計算する。同じ配列の部位は、1回だけ
      const jobs = [];
      hits.forEach((x, k) => {
        if (x.found > TOP) {
          notes.push(`${primers[k].id} の部位が ${x.found.toLocaleString()} か所見つかりました。結合の強い ${TOP.toLocaleString()} か所だけを計算しました。残りの部位と、それを使う産物は、結果に入っていません。Tm か一致率の下限を上げても減らなければ、FASTA を分けて計算してください`);
        }
        x.list = strong(x.list);
        const n = primers[k].seq.length, seen = new Map();
        for (const h of x.list) {
          const a = Math.max(0, h.at - NEED), s = h.near.slice(a, h.at + n + NEED), key = `${s}|${h.at - a}`;
          if (!seen.has(key)) seen.set(key, { item: [s, h.at - a], value: null });
          h.site = seen.get(key);
        }
        const all = [...seen.values()];
        for (let a = 0; a < all.length; a += 32) jobs.push({ k, part: all.slice(a, a + 32) });
      });
      const sites = jobs.reduce((m, j) => m + j.part.length, 0);
      done = 0;
      await share(places, jobs, async (w, { k, part }) => {
        const ta = primers[k].known ? primers[k].ta : 50, v = await w.ask('sites', { q: k, ta, items: part.map((x) => x.item) });
        part.forEach((x, j) => { x.value = v[j]; });
        done += part.length;
        progress(`見つかった部位を計算しています… ${done.toLocaleString()} / ${sites.toLocaleString()}`);
      });
      check();

      // 3. 結果をまとめる
      const rows = [], byText = primers.map(() => new Map()); // byText = プライマーごとの、鋳型の番号 -> 行
      for (const [k, x] of hits.entries()) {
        const all = [];
        for (const h of x.list) {
          if (h.site.value.length) all.push(makeRow(primers[k], k, h, h.site.value, records[h.rec]));
          await pause(() => '結果をまとめています…');
        }
        const kept = apart(all);
        x.found -= all.length - kept.length;
        kept.sort((a, b) => b.tm - a.tm || b.ident - a.ident || a.rec - b.rec || a.start - b.start || a.end - b.end || (a.strand < b.strand ? -1 : 1));
        for (const r of kept) {
          rows.push(r);
          if (!byText[k].has(r.rec)) byText[k].set(r.rec, []);
          byText[k].get(r.rec).push(r);
        }
      }
      const products = [];
      for (const { label: group, pairs } of groups) {
        const far = []; // 長すぎる産物
        for (const { label, F, R } of pairs) {
          if (!primers[F].known || !primers[R].known) continue;
          for (const [rec, fs] of byText[F]) {
            const rs = byText[R].get(rec);
            if (!rs || products.length >= PRODUCTS) continue;
            await pause(() => `産物を選んでいます… ${products.length.toLocaleString()} 個`);
            const x = bestProduct(fs, rs, maxProduct);
            if (x) products.push({ ...x, pairId: label, group, rec, name: records[rec].name, ta: primers[F].ta, level: level(x.delay), taRec: Math.min(x.fHit.taRec, x.rHit.taRec), taMax: Math.min(x.fHit.taMax, x.rHit.taMax) });
            if (x && level(x.delay) !== 'low') continue;
            const y = bestProduct(fs.slice(0, 1), rs.slice(0, 1), Infinity); // Tm の最も高い部位どうし
            if (y && y.length > maxProduct && level(y.delay) !== 'low') far.push({ label, rec, length: y.length });
          }
        }
        if (far.length) {
          const labels = [...new Set(far.map((x) => x.label))], recs = new Set(far.map((x) => x.rec)).size, least = far.reduce((m, x) => Math.min(m, x.length), Infinity);
          const where = [labels.length > 1 && `${labels.length.toLocaleString()} 通りの組み合わせ`, recs > 1 && `${recs.toLocaleString()} 本の鋳型`].filter(Boolean).join('、');
          notes.push(`${labels.length > 1 ? group : labels[0]}: Tm の最も高い F と R の部位が、${where && `${where}で、`}最大の産物長 (${maxProduct.toLocaleString()} bp) より長く離れています (${far.length > 1 ? '最も短いもので ' : ''}${least.toLocaleString()} bp)。この産物は表に入っていません`);
        }
      }
      if (products.length >= PRODUCTS) notes.push(`産物が ${PRODUCTS.toLocaleString()} 個を超えたので、残りは調べていません。Tm か一致率の下限を上げるか、プライマーか鋳型を分けて計算してください`);
      products.sort((a, b) => a.rec - b.rec || a.start - b.start || a.end - b.end);
      const partners = new Map(primers.map((p) => [p, []]));
      for (const { p, other, pairs, ...d } of dimers) {
        partners.get(p).push({ ...d, other, pairs });
        if (other !== p) partners.get(other).push({ ...d, other: p, pairs: pairs && pairs.slice().reverse() }); // 逆から読むと、相手から見た [番号, 番号] の並びになる
      }
      primers.forEach((p, k) => Object.assign(p, { found: hits[k].found, notes: primerNotes(p), dimers: dimerNotes(p, partners.get(p)) }));
      return { primers, records, rows, products, notes, workers: local ? 0 : places.length, dimers: dimers.map(({ p, other, end, all, tm, level }) => ({ a: number.get(p), b: number.get(other), end, all, tm, level })) };
    } finally {
      if (signal) signal.removeEventListener('abort', cancel);
      stop();
    }
  }

  globalThis.Primerta = { presets: DATA.presets, readPrimers, readText, search, hits: table(COLUMNS), products: table(PRODUCT_COLUMNS), LEVEL, degrees };
})();
