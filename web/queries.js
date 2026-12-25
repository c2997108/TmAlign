// プライマーの入力を読み、F と R の組を作る。どちらの計算エンジンでも使う。
(function () {
  'use strict';

  /**
   * FASTA か、1行に1本 (配列だけか、名前<TAB>配列) -> {primers: [{id, name, seq, group, role}], notes: [注意]}。
   * 名前のあとに「空白、組の名前、空白、F か R」が続いていれば、組の名前を group、F か R を role に入れる (>LCO COI F)。
   * そうでなければ、FASTA では最初の空白まで、タブで区切った行では全体 (MiFish F など) を、名前 name とする。
   * seq は、空白を除いただけの、書かれたままの文字
   */
  function readQueries(text) {
    const out = [], titles = new Map(), isSequence = (s) => /^[ACGTURYSWKMBDHVN.-]+$/i.test(s);
    let unnamed = 0;
    const add = (head, seq, whole = false) => {
      const [word, group, last = ''] = head.trim().split(/\s+/), role = last.normalize('NFKC').toUpperCase(), grouped = role === 'F' || role === 'R';
      const p = { name: (whole && !grouped ? head.trim() : word) || `q${++unnamed}`, seq: seq.replace(/\s+/g, ''), ...(grouped ? { group, role } : {}) };
      titles.set(p, grouped ? `${word} ${group} ${role}` : head.trim().replace(/\s+/g, ' ') || p.name);
      out.push(p);
    };
    if (text.trim().startsWith('>')) {
      for (const entry of text.split(/^\s*>/m).slice(1)) {
        const [head, ...lines] = entry.split(/\r\n|\r|\n/);
        add(head, lines.join(''));
      }
      return distinct(out, titles);
    }
    for (const line of text.split(/[\r\n]+/).map((x) => x.trim()).filter((x) => x)) {
      const cells = line.split('\t');
      if (cells.length > 1) {
        add(cells[0], cells[1], true);
        continue;
      }
      // 名前と配列を空白で区切った行を、つなげて1本の配列として読まないようにする。10 塩基ごとなどに空白を入れた配列は、つなげて読む
      const words = line.split(/\s+/), seq = words.pop();
      if (words.length && isSequence(seq) && seq.length >= 6 && (!words.every(isSequence) || (words.length === 1 && words[0].length < 6))) {
        throw new Error(`名前と配列の間は、空白ではなくタブで区切ってください: ${line}`);
      }
      add('', line);
    }
    return distinct(out, titles);
  }

  /**
   * 表や図で見分けられる名前 id を付ける -> readQueries() の結果。titles = プライマー -> 入力に書かれた名前の全体 (LCO COI F、Primer 3 など)。
   * ふつうは name のまま。同じ名前が2本以上あれば、書かれた名前の全体にする。それでも同じなら、番号も付ける。名前 (name と組) も配列も同じものは、1本にまとめる
   */
  function distinct(all, titles) {
    const full = ({ name, group, role }) => (group ? `${name} ${group} ${role}` : name), key = (p) => `${full(p)}\t${p.seq.toUpperCase()}`;
    const first = new Map(), names = new Map(), fulls = new Map(), notes = [];
    const put = (map, x, p) => (map.has(x) ? map.get(x).push(p) : map.set(x, [p]));
    for (const p of all) {
      if (first.has(key(p))) continue;
      first.set(key(p), p);
      put(names, p.name, p);
      put(fulls, titles.get(p), p);
    }
    const primers = [...first.values()], many = (p) => fulls.get(titles.get(p)).length > 1;
    const base = (p) => (names.get(p.name).length > 1 || many(p) ? titles.get(p) : p.name), used = new Set(primers.map(base));
    for (const p of primers) {
      p.id = base(p);
      for (let n = 1; many(p) && used.has(p.id); n++) p.id = `${base(p)} (${n})`; // 入力に書かれている名前になる番号は、飛ばす
      used.add(p.id);
    }
    const note = (list, text) => list.length && notes.push(`${text} (${list.slice(0, 5).join('、')}${list.length > 5 ? ' など' : ''})`);
    note([...new Set(all.filter((p) => first.get(key(p)) !== p).map(full))], '名前も配列も同じプライマーは、1本にまとめました');
    note([...fulls].filter(([, same]) => same.length > 1).map(([x]) => x), '名前が同じで配列の違うプライマーに、番号を付けました');
    return { primers, notes };
  }

  /**
   * F と R の組。queries = readQueries() の primers -> [{label (組の名前), named (組の名前が書かれていたか), F: [番号], R: [番号], pairs: [{label, F (番号), R (番号)}]}]。
   * pairs は、組の中の F と R のすべての組み合わせ。F か R の一方しかなければ、空になる。
   * 組の名前が書かれていないプライマーは、名前の最後の文字だけが F と R で違うもの (MiFish-F と MiFish-R) を同じ組とみなす。
   * その組の名前 (MiFish) が、ほかのプライマーに書かれた組の名前と同じなら、同じ組にする。
   * 区切りの記号だけが違う組が並ぶときは、記号も付けて見分ける (MiFish- と MiFish_)
   */
  function primerGroups(queries) {
    const names = new Set(queries.map((q) => q.group)), groups = new Map();
    queries.forEach(({ name, group, role }, k) => {
      let label = group, stem = '', key = `組の名前 ${group}`;
      if (!group) {
        role = name.slice(-1).normalize('NFKC').toUpperCase();
        if (role !== 'F' && role !== 'R') return;
        stem = name.slice(0, -1);
        label = stem.replace(/[-_\s]+$/, '') || stem || 'F/R';
        key = names.has(label) ? `組の名前 ${label}` : `名前 ${stem}`;
      }
      if (!groups.has(key)) groups.set(key, { label, stem, named: names.has(label), F: [], R: [] });
      groups.get(key)[role].push(k);
    });
    const seen = new Set(), twins = new Set(); // twins = F と R がそろった2つ以上の組が、同じ名前になるもの
    for (const g of groups.values()) if (g.F.length && g.R.length) (seen.has(g.label) ? twins : seen).add(g.label);
    return [...groups.values()].map(({ label, stem, named, F, R }) => {
      const name = (twins.has(label) && stem) || label, pair = (f, r) => (F.length * R.length > 1 ? `${name}: ${queries[f].id} × ${queries[r].id}` : name);
      return { label: name, named, F, R, pairs: F.flatMap((f) => R.map((r) => ({ label: pair(f, r), F: f, R: r }))) };
    });
  }

  Object.assign(globalThis, { readQueries, primerGroups });
})();
