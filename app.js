/* FAERS 药物警戒信号分析平台 · 纯前端静态版
 * 所有统计口径与 Dash 版一致：病例去重、PS/SS 可疑药物、ROR/PRR/IC（95% CI）。
 */
(function () {
  "use strict";

  const CFG = {};
  let G, P, Z, LN2, MIN_SIG, IC_TH, SERIES, NOTE;

  function initConfig() {
    G = CFG.groups.length; P = CFG.pts.length;
    Z = CFG.z; LN2 = Math.log(2);
    MIN_SIG = CFG.minCasesSignal; IC_TH = CFG.icThreshold;
    SERIES = CFG.series; NOTE = CFG.note;
  }
  const TABLE_COLS = ["drug", "pt", "a", "b", "c", "d", "ror", "ror_lo", "ror_hi",
    "prr", "prr_lo", "prr_hi", "ic", "ic_lo", "ic_hi", "signal_ror", "signal_ic", "signal_prr"];
  const TABLE_HEAD = { drug: "药物组", pt: "事件（PT）", a: "a", b: "b", c: "c", d: "d",
    ror: "ROR", ror_lo: "ROR 2.5%", ror_hi: "ROR 97.5%", prr: "PRR", prr_lo: "PRR 2.5%",
    prr_hi: "PRR 97.5%", ic: "IC", ic_lo: "IC 2.5%", ic_hi: "IC 97.5%",
    signal_ror: "ROR 信号", signal_ic: "IC 信号", signal_prr: "PRR 信号" };

  /* 预计算汇总表：按人口学 cell 聚合的 2x2 四格计数 */
  let M = 0, KD = 0, KE = 0, KP = 0, bgTotal = 0;
  let cQ, cS, cA, cI, cSer, cN;
  let DRUG_CI, DRUG_GI, DRUG_TAG, DRUG_V;
  let EVENT_CI, EVENT_PI, EVENT_V;
  let PAIR_CI, PAIR_GI, PAIR_TAG, PAIR_PI, PAIR_V;
  let bgMask = null;
  let KEY = null, currentTable = [], currentRows = [], tableSort = { col: "a", dir: -1 };
  let selectedPair = null, activeTab = "trend", trendOptions = [], subOptions = [];
  let trigCache = [0, Math.PI * Math.PI / 2 - 4];

  const $ = (id) => document.getElementById(id);
  const fmt = (v, nd = 2) => (v === null || v === undefined || !isFinite(v)) ? "–" : Number(v).toFixed(nd);
  const fmtInt = (v) => Number(v || 0).toLocaleString("zh-CN");

  function trigammaHalf(a) {
    // psi_1(a + 0.5)，递推至 x >= 10 后用渐近级数，与 scipy.special.polygamma(1, a+0.5) 一致
    let r = 0, x = a + 0.5;
    while (x < 10) { r += 1 / (x * x); x += 1; }
    const x2 = x * x, x3 = x2 * x, x5 = x3 * x2, x7 = x5 * x2;
    return r + 1 / x + 0.5 / x2 + (1 / 6) / x3 - (1 / 30) / x5 + (1 / 42) / x7;
  }

  function pairMetrics(a, b, c, d, n) {
    const m = { a, b, c, d, N: n };
    const keys = ["ror", "ror_lo", "ror_hi", "prr", "prr_lo", "prr_hi", "ic", "ic_lo", "ic_hi"];
    if (Math.min(a, b, c, d) <= 0) {
      keys.forEach(k => m[k] = NaN);
    } else {
      const logRor = Math.log(a) + Math.log(d) - Math.log(b) - Math.log(c);
      const seRor = Math.sqrt(1 / a + 1 / b + 1 / c + 1 / d);
      m.ror = Math.exp(logRor);
      m.ror_lo = Math.exp(logRor - Z * seRor);
      m.ror_hi = Math.exp(logRor + Z * seRor);
      const p1 = a / (a + b), p0 = c / (c + d);
      const logPrr = Math.log(p1) - Math.log(p0);
      const sePrr = Math.sqrt(1 / a - 1 / (a + b) + 1 / c - 1 / (c + d));
      m.prr = Math.exp(logPrr);
      m.prr_lo = Math.exp(logPrr - Z * sePrr);
      m.prr_hi = Math.exp(logPrr + Z * sePrr);
      m.ic = Math.log2((a + 0.5) * (n + 2) / ((a + b + 1) * (a + c + 1)));
      const icSe = Math.sqrt(trigammaHalf(a)) / LN2;
      m.ic_lo = m.ic - Z * icSe;
      m.ic_hi = m.ic + Z * icSe;
    }
    m.signal_ror = a >= MIN_SIG && isFinite(m.ror_lo) && m.ror_lo > 1;
    m.signal_prr = a >= MIN_SIG && isFinite(m.prr_lo) && m.prr_lo > 1;
    m.signal_ic = a >= MIN_SIG && isFinite(m.ic_lo) && m.ic_lo > IC_TH;
    return m;
  }

  function setGraph(id, msg) {
    const el = $(id);
    el.className = "graph";
    el.innerHTML = "";
    Plotly.newPlot(id, [], {
      template: "none",
      title: { text: msg, x: 0.5, xanchor: "center", font: { size: 15, color: "#1f2933" } },
      margin: { l: 60, r: 20, t: 60, b: 50 }
    }, { responsive: true, displaylogo: false });
  }

  function plot(id, traces, layout, note) {
    const el = $(id);
    el.className = "graph";
    el.innerHTML = "";
    const base = {
      font: { family: '-apple-system,"Segoe UI","PingFang SC","Microsoft YaHei",Arial,sans-serif', size: 12, color: "#1f2933" },
      paper_bgcolor: "#fff", plot_bgcolor: "#fff",
      margin: { l: 64, r: 24, b: 56, t: 64 },
      legend: { orientation: "h", yanchor: "bottom", y: 1.02, xanchor: "right", x: 1, font: { size: 11 }, bgcolor: "rgba(0,0,0,0)" },
      hoverlabel: { bgcolor: "white", bordercolor: "#d9dee5", font: { size: 12, color: "#1f2933" } },
      hovermode: "closest",
    };
    const merged = Object.assign(base, layout);
    if (note) {
      merged.annotations = (merged.annotations || []).concat([{
        xref: "paper", yref: "paper", x: 0, y: -0.02, text: note, showarrow: false,
        xanchor: "left", yanchor: "top", font: { size: 10, color: "#6b7280" }
      }]);
    }
    Plotly.newPlot(id, traces, merged, { responsive: true, displaylogo: false });
  }

  /* ---------- 数据加载（预计算汇总表） ---------- */
  function parseData(text) {
    const blocks = {};
    let cur = null;
    for (const line of text.split("\n")) {
      if (line === "CELLS" || line === "DRUG" || line === "EVENT" || line === "PAIR") {
        cur = []; blocks[line] = cur; continue;
      }
      if (cur !== null && line) cur.push(line);
    }
    const cells = blocks["CELLS"] || [];
    M = cells.length;
    cQ = new Uint8Array(M); cS = new Uint8Array(M); cA = new Uint8Array(M);
    cI = new Uint8Array(M); cSer = new Uint8Array(M); cN = new Int32Array(M);
    for (let k = 0; k < M; k++) {
      const p = cells[k].split("|");
      cQ[k] = +p[0]; cS[k] = +p[1]; cA[k] = +p[2];
      cI[k] = +p[3]; cSer[k] = +p[4]; cN[k] = +p[5];
    }
    function load4(rows, ct, gt, tt, vt) {
      const n = rows.length; const a = new ct(n), b = new gt(n), c = new tt(n), d = new Int32Array(n);
      for (let i = 0; i < n; i++) {
        const p = rows[i].split("|");
        a[i] = +p[0]; b[i] = +p[1]; c[i] = +p[2]; d[i] = +p[3];
      }
      return [n, a, b, c, d];
    }
    const drugRows = blocks["DRUG"] || [];
    [KD, DRUG_CI, DRUG_GI, DRUG_TAG, DRUG_V] = load4(drugRows, Uint16Array, Uint8Array, Uint8Array);
    const eventRows = blocks["EVENT"] || [];
    KE = eventRows.length;
    EVENT_CI = new Uint16Array(KE); EVENT_PI = new Uint16Array(KE); EVENT_V = new Int32Array(KE);
    for (let i = 0; i < KE; i++) {
      const p = eventRows[i].split("|");
      EVENT_CI[i] = +p[0]; EVENT_PI[i] = +p[1]; EVENT_V[i] = +p[2];
    }
    const pairRows = blocks["PAIR"] || [];
    KP = pairRows.length;
    PAIR_CI = new Uint16Array(KP); PAIR_GI = new Uint8Array(KP);
    PAIR_TAG = new Uint8Array(KP); PAIR_PI = new Uint16Array(KP); PAIR_V = new Int32Array(KP);
    for (let i = 0; i < KP; i++) {
      const p = pairRows[i].split("|");
      PAIR_CI[i] = +p[0]; PAIR_GI[i] = +p[1]; PAIR_TAG[i] = +p[2];
      PAIR_PI[i] = +p[3]; PAIR_V[i] = +p[4];
    }
  }

  /* ---------- 核心计算 ---------- */
  function selectedValues(id, single) {
    const el = $(id);
    if (single) return el.value ? [el.value] : [];
    return Array.from(el.selectedOptions).map(o => o.value).filter(v => v !== "");
  }

  function tagAllowed(key) {
    // tag=1 含 PS/SS；tag=2 仅 C（且不含 PS/SS）
    return key.roles.includes("C") ? 3 : 1;
  }

  function bgIndices(key) {
    const qs = new Set(key.quarters.map(v => CFG.quarters.indexOf(v)));
    const ss = new Set(key.sex.map(v => CFG.sexes.indexOf(v)));
    const aa = new Set(key.age.map(v => CFG.ages.indexOf(v)));
    const ii = new Set(key.indication.map(v => CFG.inds.indexOf(v)));
    const ser = key.serious;
    const out = [];
    bgMask = new Uint8Array(M);
    bgTotal = 0;
    for (let ci = 0; ci < M; ci++) {
      if (qs.size && !qs.has(cQ[ci])) continue;
      if (ss.size && !ss.has(cS[ci])) continue;
      if (aa.size && !aa.has(cA[ci])) continue;
      if (ii.size && !ii.has(cI[ci])) continue;
      if (ser !== null && cSer[ci] !== ser) continue;
      bgMask[ci] = 1;
      out.push(ci);
      bgTotal += cN[ci];
    }
    return out;
  }

  function drugCaseCount(bg, key) {
    const tm = tagAllowed(key);
    const gs = new Set(key.groups.map(v => CFG.groups.indexOf(v)));
    let s = 0;
    for (let i = 0; i < KD; i++) {
      if (!bgMask[DRUG_CI[i]] || !(tm & DRUG_TAG[i]) || !gs.has(DRUG_GI[i])) continue;
      s += DRUG_V[i];
    }
    return s;
  }

  function computePairs(bg, key) {
    const n = bgTotal;
    const tm = tagAllowed(key);
    const a = new Int32Array(G * P), nDrug = new Int32Array(G), nEvent = new Int32Array(P);
    for (let i = 0; i < KD; i++) {
      if (!bgMask[DRUG_CI[i]] || !(tm & DRUG_TAG[i])) continue;
      nDrug[DRUG_GI[i]] += DRUG_V[i];
    }
    for (let i = 0; i < KE; i++) {
      if (!bgMask[EVENT_CI[i]]) continue;
      nEvent[EVENT_PI[i]] += EVENT_V[i];
    }
    for (let i = 0; i < KP; i++) {
      if (!bgMask[PAIR_CI[i]] || !(tm & PAIR_TAG[i])) continue;
      a[PAIR_GI[i] * P + PAIR_PI[i]] += PAIR_V[i];
    }
    return { n, a, nDrug, nEvent };
  }

  function queryTable(bg, key) {
    const cp = computePairs(bg, key);
    const rows = [];
    const gs = new Set(key.groups.map(v => CFG.groups.indexOf(v)));
    for (let gi = 0; gi < G; gi++) {
      if (!gs.has(gi)) continue;
      for (let pi = 0; pi < P; pi++) {
        const av = cp.a[gi * P + pi];
        if (av <= 0) continue;
        const b = cp.nDrug[gi] - av, c = cp.nEvent[pi] - av, d = cp.n - av - b - c;
        const m = pairMetrics(av, b, c, d, cp.n);
        m.grp = CFG.groups[gi]; m.pt = CFG.pts[pi];
        rows.push(m);
      }
    }
    return rows;
  }

  function resolvePts(table, key, minA, topN) {
    const cands = key.panel === "自定义 PT…" ? key.customPts
      : key.panel === "事件簇" ? Object.keys(CFG.clusters)
      : (CFG.panels[key.panel] || []);
    const candSet = new Set(cands);
    const sums = new Map();
    for (let i = 0; i < table.length; i++) {
      const r = table[i];
      if (r.a < minA || !candSet.has(r.pt)) continue;
      sums.set(r.pt, (sums.get(r.pt) || 0) + r.a);
    }
    const ordered = Array.from(sums.entries()).sort((x, y) => y[1] - x[1]).map(x => x[0]);
    if (ordered.length || key.panel !== "自定义 PT…") return ordered.slice(0, topN);
    const all = new Map();
    for (let i = 0; i < table.length; i++) {
      if (table[i].a < minA) continue;
      all.set(table[i].pt, (all.get(table[i].pt) || 0) + table[i].a);
    }
    return Array.from(all.entries()).sort((x, y) => y[1] - x[1]).map(x => x[0]).slice(0, topN);
  }

  function quarterlyCounts(bg, key) {
    const giList = key.groups.map(g => CFG.groups.indexOf(g));
    const qiList = key.quarters.map(q => CFG.quarters.indexOf(q));
    const mat = qiList.map(() => giList.map(() => 0));
    const qPos = new Map(qiList.map((v, i) => [v, i]));
    const gPos = new Map(giList.map((v, i) => [v, i]));
    const tm = tagAllowed(key);
    for (let i = 0; i < KD; i++) {
      if (!bgMask[DRUG_CI[i]] || !(tm & DRUG_TAG[i])) continue;
      const gp = gPos.get(DRUG_GI[i]); if (gp === undefined) continue;
      const qp = qPos.get(cQ[DRUG_CI[i]]); if (qp === undefined) continue;
      mat[qp][gp] += DRUG_V[i];
    }
    return { quarters: key.quarters, groups: key.groups, mat };
  }

  function quarterlyMetrics(bgAll, key, grpKey, ptKey) {
    const gi = CFG.groups.indexOf(grpKey), pi = CFG.pts.indexOf(ptKey);
    const tm = tagAllowed(key);
    const qPos = new Map(key.quarters.map((q, i) => [CFG.quarters.indexOf(q), i]));
    const K = key.quarters.length;
    const ns = new Int32Array(K), drug = new Int32Array(K), ev = new Int32Array(K), aa = new Int32Array(K);
    for (let ci = 0; ci < M; ci++) {
      if (!bgMask[ci]) continue;
      const qp = qPos.get(cQ[ci]); if (qp !== undefined) ns[qp] += cN[ci];
    }
    for (let i = 0; i < KD; i++) {
      if (!bgMask[DRUG_CI[i]] || DRUG_GI[i] !== gi || !(tm & DRUG_TAG[i])) continue;
      const qp = qPos.get(cQ[DRUG_CI[i]]); if (qp !== undefined) drug[qp] += DRUG_V[i];
    }
    for (let i = 0; i < KE; i++) {
      if (!bgMask[EVENT_CI[i]] || EVENT_PI[i] !== pi) continue;
      const qp = qPos.get(cQ[EVENT_CI[i]]); if (qp !== undefined) ev[qp] += EVENT_V[i];
    }
    for (let i = 0; i < KP; i++) {
      if (!bgMask[PAIR_CI[i]] || PAIR_GI[i] !== gi || PAIR_PI[i] !== pi || !(tm & PAIR_TAG[i])) continue;
      const qp = qPos.get(cQ[PAIR_CI[i]]); if (qp !== undefined) aa[qp] += PAIR_V[i];
    }
    return key.quarters.map((q, qi) => {
      const a = aa[qi], b = drug[qi] - a, c = ev[qi] - a, d = ns[qi] - a - b - c;
      return Object.assign({ quarter: q }, pairMetrics(a, b, c, d, ns[qi]));
    });
  }

  function subgroupTable(bg, key, grpKey, pts) {
    const gi = CFG.groups.indexOf(grpKey);
    const ptList = pts.map(p => CFG.pts.indexOf(p)).filter(p => p >= 0);
    const ptSet = new Set(ptList);
    const ptPos = new Map(ptList.map((p, i) => [p, i]));
    const tm = tagAllowed(key);
    const nAges = CFG.ages.length;
    const nB = CFG.sexes.length * nAges, nP = ptList.length;
    const ns = new Int32Array(nB), drug = new Int32Array(nB);
    const ev = new Int32Array(nB * nP), aa = new Int32Array(nB * nP);
    const bidx = (ci) => cS[ci] * nAges + cA[ci];
    for (let ci = 0; ci < M; ci++) if (bgMask[ci]) ns[bidx(ci)] += cN[ci];
    for (let i = 0; i < KD; i++) {
      if (!bgMask[DRUG_CI[i]] || DRUG_GI[i] !== gi || !(tm & DRUG_TAG[i])) continue;
      drug[bidx(DRUG_CI[i])] += DRUG_V[i];
    }
    for (let i = 0; i < KE; i++) {
      if (!bgMask[EVENT_CI[i]]) continue;
      const pp = ptPos.get(EVENT_PI[i]); if (pp === undefined) continue;
      ev[bidx(EVENT_CI[i]) * nP + pp] += EVENT_V[i];
    }
    for (let i = 0; i < KP; i++) {
      if (!bgMask[PAIR_CI[i]] || PAIR_GI[i] !== gi || !(tm & PAIR_TAG[i])) continue;
      const pp = ptPos.get(PAIR_PI[i]); if (pp === undefined) continue;
      aa[bidx(PAIR_CI[i]) * nP + pp] += PAIR_V[i];
    }
    const rows = [];
    for (let s = 0; s < CFG.sexes.length; s++) {
      for (let a = 0; a < nAges; a++) {
        const b = s * nAges + a, nsub = ns[b], dcount = drug[b];
        if (!nsub) continue;
        for (let pp = 0; pp < nP; pp++) {
          const av = aa[b * nP + pp];
          const evv = ev[b * nP + pp];
          const bb = dcount - av, cc = evv - av, dd = nsub - av - bb - cc;
          const m = pairMetrics(av, bb, cc, dd, nsub);
          m.grp = CFG.groups[gi]; m.pt = CFG.pts[ptList[pp]];
          m.sex = CFG.sexes[s]; m.age_band = CFG.ages[a]; m.n_sub = nsub;
          m.sparse = av < MIN_SIG;
          rows.push(m);
        }
      }
    }
    return rows;
  }

  /* ---------- 图表渲染 ---------- */
  function dateToQuarter(d) {
    const dt = new Date(d);
    return dt.getFullYear() + "Q" + (Math.floor(dt.getMonth() / 3) + 1);
  }

  function renderTrend(key, bg) {
    const counts = quarterlyCounts(bg, key);
    const total = counts.mat.reduce((s, row) => s + row.reduce((x, y) => x + y, 0), 0);
    if (!total) { setGraph("trend-graph", "当前筛选下所选药物在这些季度没有任何报告，请放宽筛选或换季度"); return; }
    const pair = $("trend-pair").value;
    if (!pair) { setGraph("trend-graph", "请选择药物–事件对（选择后自动刷新，或点击右侧放大镜手动刷新）"); return; }
    const parts = pair.split("||"), grp = parts[0], pt = parts[1];
    const m = quarterlyMetrics(bg, key, grp, pt);
    const traces = [];
    counts.groups.forEach((g, gi) => {
      // 上图：季度堆叠面积
      const name = CFG.labels[g] || g;
      traces.push({
        x: counts.quarters, y: counts.mat.map(r => r[gi]), name,
        mode: "lines+markers", type: "scatter",
        line: { color: SERIES[gi % SERIES.length], width: 1 },
        marker: { size: 6 }, fillcolor: SERIES[gi % SERIES.length], stackgroup: "one",
        hovertemplate: name + "：%{y:,} 例<extra></extra>"
      });
    });
    const valid = new Set(counts.quarters);
    const kinds = { approval: ["批准", CFG.eventColors.approval],
      regulatory: ["监管", CFG.eventColors.regulatory],
      literature: ["文献", CFG.eventColors.literature] };
    const anns = [], shapes = [];
    CFG.events.forEach((ev, idx) => {
      const q = dateToQuarter(ev.date);
      if (!valid.has(q)) return;
      const [lab, color] = kinds[ev.kind] || [ev.kind, "#888"];
      shapes.push({ type: "line", xref: "x", yref: "paper", x0: q, x1: q, y0: 0.42, y1: 1,
        line: { color, dash: "dash", width: 1.5 } });
      anns.push({ x: q, y: 1.0, yref: "y domain", text: "<b>" + lab + "</b> " + ev.label,
        showarrow: true, arrowhead: 0, arrowcolor: color, arrowwidth: 1,
        ax: 0, ay: -10 - (idx % 2) * 18, xanchor: "left", yanchor: "bottom",
        font: { size: 9.5, color }, bgcolor: "rgba(255,255,255,0.88)",
        bordercolor: "rgba(0,0,0,0.08)", borderwidth: 0.5, borderpad: 2, textangle: -25 });
    });
    traces.push({
      x: m.map(r => r.quarter), y: m.map(r => r.ror),
      name: (CFG.labels[grp] || grp) + "–" + pt + " ROR",
      mode: "lines+markers", type: "scatter", xaxis: "x2", yaxis: "y2",
      line: { color: "#D55E00", width: 3 }, marker: { size: 6 },
      error_y: { type: "data", symmetric: false,
        array: m.map(r => isFinite(r.ror_hi) ? r.ror_hi - r.ror : 0),
        arrayminus: m.map(r => isFinite(r.ror_lo) ? r.ror - r.ror_lo : 0), color: "#D55E00" },
      customdata: m.map(r => [r.a, r.ic]),
      hovertemplate: "ROR=%{y:.2f}<br>a=%{customdata[0]:.0f}<br>IC=%{customdata[1]:.2f}<extra></extra>"
    });
    const layout = {
      title: { text: "季度报告数趋势与监管/文献事件标注（按 FDA 接收日期所在季度）", x: 0, xanchor: "left", y: 0.985, yanchor: "top", font: { size: 15 } },
      legend: { orientation: "h", yanchor: "bottom", y: 1.0, xanchor: "left", x: 0, font: { size: 11 } },
      margin: { l: 65, r: 25, t: 170, b: 75 },
      height: 690, hovermode: "x unified",
      xaxis: { type: "category", anchor: "y", linecolor: "#d9dee5", gridcolor: "#eef1f4", showticklabels: false },
      xaxis2: { type: "category", anchor: "y2", matches: "x", linecolor: "#d9dee5", gridcolor: "#eef1f4" },
      yaxis: { domain: [0.42, 1], anchor: "x", title: "报告数（去重病例）", linecolor: "#d9dee5", gridcolor: "#eef1f4" },
      yaxis2: { domain: [0, 0.34], anchor: "x2", title: "ROR (95% CI)", type: "log",
        tickvals: [0.25, 0.5, 1, 2, 5, 10, 20, 50],
        ticktext: ["0.25", "0.5", "1", "2", "5", "10", "20", "50"],
        linecolor: "#d9dee5", gridcolor: "#eef1f4" },
      shapes: shapes.concat([
        { type: "line", xref: "x2", yref: "y2", x0: counts.quarters[0], x1: counts.quarters[counts.quarters.length - 1],
          y0: 1, y1: 1, line: { color: "#555", dash: "dot" } }
      ])
    };
    anns.push({ xref: "paper", yref: "paper", x: 0, y: -0.12, text: NOTE, showarrow: false, xanchor: "left", yanchor: "top", font: { size: 10, color: "#6b7280" } });
    layout.annotations = anns;
    plot("trend-graph", traces, layout, null);
  }

  function renderHeat(key, bg) {
    const table = queryTable(bg, key);
    const minA = key.min_a, topN = key.top_n;
    const filtered = table.filter(r => r.a >= minA);
    if (!filtered.length) {
      const msg = "即使把最少报告数调至 a≥" + minA + "，当前筛选下仍无满足条件的药物–事件配对。请把 a 调回 1、切换事件面板或放宽筛选。";
      $("heat-alert").innerHTML = '<div class="note">' + msg + "</div>";
      setGraph("heat-graph", msg); subOptions = []; return;
    }
    const pts = resolvePts(filtered, key, 1, topN);
    if (!pts.length) {
      const msg = "事件面板「" + key.panel + "」在当前筛选下没有可展示的 PT。请切换事件面板，或选择“自定义 PT…”搜索库中实际存在的 PT。";
      $("heat-alert").innerHTML = '<div class="note">' + msg + "</div>";
      setGraph("heat-graph", msg); subOptions = []; return;
    }
    const metric = key.metric, mName = CFG.metricChoices[metric] || metric;
    const sub = filtered.filter(r => key.groups.includes(r.grp) && pts.includes(r.pt));
    const allNa = sub.every(r => !isFinite(r[metric]));
    if (allNa) {
      const msg = "当前指标「" + mName + "」全部为无效值（四格表存在空格或背景不足，例如 d≤0）。建议切换为其他指标（ROR / IC / PRR），或放宽时间/人群/药物筛选。";
      $("heat-alert").innerHTML = '<div class="note">' + msg + "</div>";
      setGraph("heat-graph", msg); subOptions = []; return;
    }
    $("heat-alert").innerHTML = "";
    const byKey = new Map(sub.map(r => [r.grp + "||" + r.pt, r]));
    const isLog = metric === "ror" || metric === "prr";
    const cols = key.groups.map(g => CFG.labels[g] || g);
    const z = [], text = [], custom = [];
    pts.forEach(pt => {
      const zr = [], tr = [], cr = [];
      key.groups.forEach(g => {
        const r = byKey.get(g + "||" + pt);
        const av = r ? r.a : null, mv = r ? r[metric] : NaN;
        let plotV = mv;
        if (isLog && isFinite(mv)) plotV = Math.log2(Math.min(8, Math.max(0.25, mv)));
        zr.push(plotV);
        tr.push(isFinite(mv) ? mv.toFixed(2) + "<br>a=" + av : (av !== null ? "a=" + av : ""));
        cr.push([av || 0, r ? r[metric + "_lo"] : NaN, r ? r[metric + "_hi"] : NaN,
          r ? r.ic_lo : NaN, mv]);
      });
      z.push(zr); text.push(tr); custom.push(cr);
    });
    const diverging = [[0, "#24486b"], [0.25, "#7fa3c0"], [0.5, "#f2f2f0"], [0.75, "#e0a68a"], [1, "#9c3b1e"]];
    const colorbar = isLog
      ? { title: mName + "<br>(log2 色阶)", len: 0.8, tickvals: [-2, -1, 0, 1, 2, 3], ticktext: ["0.25", "0.5", "1", "2", "4", "8"] }
      : { title: metric === "ic" ? "IC" : mName, len: 0.8 };
    const trace = {
      type: "heatmap", z, x: cols, y: pts, colorscale: diverging,
      zmin: isLog ? Math.log2(0.25) : (metric === "ic" ? -4 : null),
      zmax: isLog ? Math.log2(8) : (metric === "ic" ? 6 : null),
      colorbar,
      text, texttemplate: "<b>%{text}</b>", textfont: { size: 10 },
      customdata: custom,
      hovertemplate: "<b>%{y}</b> × <b>%{x}</b><br>" +
        "报告数 a = %{customdata[0]:.0f}<br>" + mName +
        " = %{customdata[4]:.2f} (95% CI %{customdata[1]:.2f}–%{customdata[2]:.2f})<br>" +
        "IC025 = %{customdata[3]:.2f}<extra></extra>"
    };
    const layout = {
      title: { text: "药物 × 事件 共现热图（颜色=" + mName + "，格内=指标值及报告数 a）", x: 0, font: { size: 14 } },
      xaxis: { title: null, side: "top" },
      yaxis: { autorange: "reversed", tickvals: pts,
        ticktext: pts.map(p => p.length <= 40 ? p : p.slice(0, 39) + "…"), tickfont: { size: 11 } },
      height: Math.max(420, 34 * pts.length + 160),
      margin: { l: 190, r: 24, b: 70, t: 64 }
    };
    plot("heat-graph", [trace], layout, NOTE);
    subOptions = pts;
    populateSubOptions();
  }

  function renderPairDetail() {
    if (!selectedPair || !KEY) {
      $("pair-detail").textContent = "点击热图任一单元格，实时计算该药物-事件对的 2×2 列联表与 ROR / PRR / IC。";
      return;
    }
    const grp = CFG.groups.find(g => (CFG.labels[g] || g) === selectedPair.grp_label);
    const pt = selectedPair.pt;
    if (!grp) return;
    const bg = bgIndices(KEY);
    const gi = CFG.groups.indexOf(grp), pi = CFG.pts.indexOf(pt);
    const tm = tagAllowed(KEY);
    let a = 0, drug = 0, event = 0;
    for (let i = 0; i < KD; i++) {
      if (bgMask[DRUG_CI[i]] && DRUG_GI[i] === gi && (tm & DRUG_TAG[i])) drug += DRUG_V[i];
    }
    for (let i = 0; i < KE; i++) {
      if (bgMask[EVENT_CI[i]] && EVENT_PI[i] === pi) event += EVENT_V[i];
    }
    for (let i = 0; i < KP; i++) {
      if (bgMask[PAIR_CI[i]] && PAIR_GI[i] === gi && PAIR_PI[i] === pi && (tm & PAIR_TAG[i])) a += PAIR_V[i];
    }
    const b = drug - a, c = event - a, d = bgTotal - a - b - c;
    const m = pairMetrics(a, b, c, d, bgTotal);
    const tag = (ok) => '<span class="tag ' + (ok ? "tag-ok" : "tag-no") + '">' + (ok ? "有信号" : "未达判定") + "</span>";
    $("pair-detail").innerHTML =
      "<h3>" + (CFG.labels[grp] || grp) + " × " + pt + "</h3>" +
      '<table class="grid"><tr><th></th><th>目标事件</th><th>其他事件</th><th>合计</th></tr>' +
      "<tr><th>目标药物</th><td>" + a + "</td><td>" + b + "</td><td>" + (a + b) + "</td></tr>" +
      "<tr><th>其他药物</th><td>" + c + "</td><td>" + d + "</td><td>" + (c + d) + "</td></tr>" +
      "<tr><th>合计</th><td>" + (a + c) + "</td><td>" + (b + d) + "</td><td>" + m.N + "</td></tr></table>" +
      '<div class="kv"><div><b>ROR</b>' + fmt(m.ror) + " (" + fmt(m.ror_lo) + "–" + fmt(m.ror_hi) + ")</div>" +
      "<div><b>PRR</b>" + fmt(m.prr) + " (" + fmt(m.prr_lo) + "–" + fmt(m.prr_hi) + ")</div>" +
      "<div><b>IC</b>" + fmt(m.ic) + " (" + fmt(m.ic_lo) + "–" + fmt(m.ic_hi) + ")</div></div>" +
      "<p><b>信号判定　</b>ROR（a≥" + MIN_SIG + " 且下限>1）" + tag(m.signal_ror) +
      "　PRR（a≥" + MIN_SIG + " 且下限>1）" + tag(m.signal_prr) +
      "　IC（a≥" + MIN_SIG + " 且 IC025>" + IC_TH + "）" + tag(m.signal_ic) + "</p>" +
      '<p class="hint">参照队列 N=' + fmtInt(m.N) + " 个去重病例（药物角色：" + KEY.roles.join("+") +
      "）。参照组为队列中未使用该药物组的全部其他报告。</p>";
  }

  function renderSub(key, bg) {
    const pts = selectedValues("sub-pts", false);
    if (!pts.length) { setGraph("sub-graph", "请在上方选择亚组事件（选择后自动刷新，或点击右侧放大镜手动刷新）"); return; }
    if (!bg.length) { setGraph("sub-graph", "当前筛选人群为 0 例，请放宽筛选"); return; }
    const focus = key.groups.filter(g => CFG.focusGroups.includes(g));
    const gs = focus.length ? focus : key.groups;
    let rows = [];
    gs.forEach(g => { rows = rows.concat(subgroupTable(bg, key, g, pts)); });
    if (!rows.length) { setGraph("sub-graph", "亚组无数据，请放宽筛选或改选亚组事件"); return; }
    const view = document.querySelector('input[name="sub-view"]:checked');
    const mode = view ? view.value : "small";
    if (mode === "forest") {
      const pt = pts[0], d = rows.filter(r => r.pt === pt);
      const cells = Array.from(new Set(d.map(r => r.sex + " / " + r.age_band)));
      const labels = Array.from(new Set(d.map(r => CFG.labels[r.grp] || r.grp)));
      const traces = labels.map(lab => {
        const byCell = new Map(d.filter(r => (CFG.labels[r.grp] || r.grp) === lab).map(r => [r.sex + " / " + r.age_band, r]));
        return {
          type: "scatter", mode: "markers", name: lab, x: cells.map(c => byCell.get(c) ? byCell.get(c).ror : null), y: cells,
          marker: { size: 9, symbol: "square", opacity: 1 },
          error_x: { type: "data", symmetric: false,
            array: cells.map(c => byCell.get(c) ? Math.max(0, byCell.get(c).ror_hi - byCell.get(c).ror) : 0),
            arrayminus: cells.map(c => byCell.get(c) ? Math.max(0, byCell.get(c).ror - byCell.get(c).ror_lo) : 0) },
          customdata: cells.map(c => byCell.get(c) ? [byCell.get(c).a, byCell.get(c).n_sub] : [0, 0]),
          hovertemplate: lab + "<br>%{y}<br>ROR=%{x:.2f} (a=%{customdata[0]:.0f}, 亚组 n=%{customdata[1]:.0f})<extra></extra>"
        };
      });
      const layout = {
        title: { text: pt + "：各药物组 × 亚组的 ROR（95% CI）", x: 0, font: { size: 14 } },
        xaxis: { type: "log", title: "ROR (log)", linecolor: "#d9dee5", gridcolor: "#eef1f4" },
        yaxis: { autorange: "reversed", linecolor: "#d9dee5", gridcolor: "#eef1f4" },
        shapes: [{ type: "line", xref: "x", yref: "paper", x0: 1, x1: 1, y0: 0, y1: 1, line: { color: "#555", dash: "dot" } }],
        height: Math.max(380, 28 * cells.length + 120), margin: { l: 170, r: 20, t: 60, b: 140 }
      };
      plot("sub-graph", traces, layout, NOTE);
      return;
    }
    const g0 = gs[0], sub = rows.filter(r => r.grp === g0);
    const sexes = ["女", "男", "未知"].filter(s => sub.some(r => r.sex === s));
    const ages = CFG.ages;
    const colors = { "女": "#b06a8c", "男": "#1f5f8b", "未知": "#9aa3b2" };
    const nRows = pts.length, nCols = sexes.length;
    const traces = [], anns = [], shapes = [];
    const layout = {
      title: { text: (CFG.labels[g0] || g0) + "：各年龄/性别亚组的 ROR（柱=点估计，须=95% CI；空框柱=a<" + MIN_SIG + "）", x: 0, font: { size: 14 } },
      barmode: "group", height: Math.max(420, 300 * nRows + 60),
      margin: { l: 190, r: 20, t: 70, b: 130 },
      legend: { orientation: "h", yanchor: "top", y: -0.07, xanchor: "left", x: 0, font: { size: 11 } },
      annotations: anns, shapes
    };
    pts.forEach((pt, i) => {
      sexes.forEach((s, j) => {
        const idx = i * nCols + j + 1;
        const xd = [j / nCols + 0.015, (j + 1) / nCols - 0.015];
        const yd = [(nRows - 1 - i) / nRows + 0.035, (nRows - i) / nRows - 0.015];
        const byAge = new Map(sub.filter(r => r.pt === pt && r.sex === s).map(r => [r.age_band, r]));
        traces.push({
          type: "bar", name: s, legendgroup: s, showlegend: i === 0,
          xaxis: "x" + idx, yaxis: "y" + idx,
          x: ages, y: ages.map(a => byAge.has(a) ? byAge.get(a).ror : null),
          marker: { color: colors[s], opacity: 0.85 },
          error_y: { type: "data", symmetric: false,
            array: ages.map(a => byAge.has(a) ? Math.max(0, byAge.get(a).ror_hi - byAge.get(a).ror) : 0),
            arrayminus: ages.map(a => byAge.has(a) ? Math.max(0, byAge.get(a).ror - byAge.get(a).ror_lo) : 0),
            color: "#444" },
          customdata: ages.map(a => byAge.has(a) ? [byAge.get(a).a, byAge.get(a).n_sub] : [0, 0]),
          hovertemplate: "年龄 %{x}<br>ROR=%{y:.2f}<br>a=%{customdata[0]:.0f} / 亚组病例 %{customdata[1]:.0f}<extra></extra>"
        });
        layout["xaxis" + idx] = { type: "category", anchor: "y" + idx, domain: xd,
          showticklabels: i === nRows - 1, tickfont: { size: 10 }, linecolor: "#d9dee5", gridcolor: "#eef1f4" };
        layout["yaxis" + idx] = { type: "log", anchor: "x" + idx, domain: yd,
          title: j === 0 ? ptShort(pt) + "<br>ROR" : null,
          titlefont: { size: 10 }, tickfont: { size: 9 },
          tickvals: [0.25, 0.5, 1, 2, 5, 10, 20, 50],
          ticktext: ["0.25", "0.5", "1", "2", "5", "10", "20", "50"],
          linecolor: "#d9dee5", gridcolor: "#eef1f4" };
        shapes.push({ type: "line", xref: "paper", yref: "y" + idx,
          x0: xd[0], x1: xd[1], y0: 1, y1: 1, line: { color: "#888", dash: "dot", width: 1 } });
      });
    });
    sexes.forEach((s, j) => anns.push({ text: s === "未知" ? "性别未知" : s + "性",
      xref: "paper", yref: "paper", x: (j + 0.5) / nCols, y: 1.01,
      showarrow: false, xanchor: "center", font: { size: 11, color: "#1f2933" } }));
    anns.push({ xref: "paper", yref: "paper", x: 0, y: -0.14, text: NOTE,
      showarrow: false, xanchor: "left", yanchor: "top", font: { size: 10, color: "#6b7280" } });
    plot("sub-graph", traces, layout, null);
  }
  function ptShort(s) { return s.length <= 38 ? s : s.slice(0, 37) + "…"; }

  function renderTable(key, bg) {
    let rows = queryTable(bg, key).filter(r => r.a >= key.min_a);
    const fltEl = document.querySelector('input[name="table-filter"]:checked');
    const flt = fltEl ? fltEl.value : "all";
    if (flt === "ror") rows = rows.filter(r => r.signal_ror);
    else if (flt === "ic") rows = rows.filter(r => r.signal_ic);
    else if (flt === "prr") rows = rows.filter(r => r.signal_prr);
    rows.sort((x, y) => x.grp.localeCompare(y.grp) || y.a - x.a);
    currentRows = rows;
    renderTableBody();
  }

  function renderTableBody() {
    const col = tableSort.col, dir = tableSort.dir;
    const rows = currentRows.slice().sort((x, y) => {
      const xv = col === "drug" ? (CFG.labels[x.grp] || x.grp) : (col === "pt" ? x.pt : x[col]);
      const yv = col === "drug" ? (CFG.labels[y.grp] || y.grp) : (col === "pt" ? y.pt : y[col]);
      if (xv === yv) return 0;
      if (typeof xv === "number") return (xv - yv) * dir;
      return String(xv).localeCompare(String(yv), "zh-CN") * dir;
    });
    $("signal-head").innerHTML = TABLE_COLS.map(c =>
      '<th data-col="' + c + '">' + TABLE_HEAD[c] + (c === col ? (dir < 0 ? " ↓" : " ↑") : "") + "</th>").join("");
    $("table-empty").style.display = rows.length ? "none" : "flex";
    $("table-empty").textContent = KEY ? "当前筛选下无满足条件的记录" : "请先在左侧选择筛选条件";
    $("signal-body").innerHTML = rows.map(r => {
      const vals = TABLE_COLS.map(c => {
        if (c === "drug") return CFG.labels[r.grp] || r.grp;
        if (c === "pt") return r.pt;
        if (c === "signal_ror" || c === "signal_ic" || c === "signal_prr") return r[c] ? "●" : "";
        if (c === "a" || c === "b" || c === "c" || c === "d") return String(Math.round(r[c]));
        return isFinite(r[c]) ? Number(r[c]).toFixed(2) : "–";
      });
      return '<tr class="' + (r.signal_ror ? "sig" : "") + '">' + vals.map(v => "<td>" + v + "</td>").join("") + "</tr>";
    }).join("");
    Array.from($("signal-head").querySelectorAll("th")).forEach(th => {
      th.onclick = () => {
        const c = th.dataset.col;
        tableSort = { col: c, dir: tableSort.col === c ? -tableSort.dir : -1 };
        renderTableBody();
      };
    });
  }

  function renderAll() {
    if (!KEY) return;
    const bg = bgIndices(KEY);
    currentTable = queryTable(bg, KEY);
    if (activeTab === "trend") renderTrend(KEY, bg);
    else if (activeTab === "heat") renderHeat(KEY, bg);
    else if (activeTab === "sub") renderSub(KEY, bg);
    else renderTable(KEY, bg);
  }

  /* ---------- 折叠式下拉（复刻 Dash dcc.Dropdown） ---------- */
  const DD_IDS = ["groups", "quarters", "sex", "age", "indication", "roles", "panel",
    "custom-pts", "trend-pair", "sub-pts"];

  function ddWrap(id) { return $("dd-" + id); }

  function closeAllDropdowns(except) {
    DD_IDS.forEach(id => {
      const w = ddWrap(id);
      if (w && w !== except) w.classList.remove("dd-open");
    });
  }

  function renderDropdown(id) {
    const sel = $(id), w = ddWrap(id);
    if (!sel || !w) return;
    const multi = sel.multiple;
    const opts = Array.from(sel.options).filter(o => o.value !== "");
    const chosen = opts.filter(o => o.selected);
    const ph = sel.dataset.placeholder || "请选择";
    const clearable = !multi && chosen.length > 0 && id !== "sex" && id !== "indication";

    const values = w.querySelector(".dd-values");
    let html = "";
    if (!chosen.length) {
      html = '<span class="dd-placeholder">' + ph + "</span>";
    } else if (!multi) {
      html = '<span class="dd-single">' + chosen[0].textContent + "</span>";
    } else {
      html = chosen.map(o => '<span class="dd-chip" data-val="' + o.value.replace(/"/g, "&quot;") +
        '"><span>' + o.textContent + '</span><i title="移除">×</i></span>').join("");
    }
    values.innerHTML = html;
    const oldClear = w.querySelector(".dd-clear");
    if (oldClear) oldClear.remove();
    if (clearable) {
      const clr = document.createElement("span");
      clr.className = "dd-clear"; clr.textContent = "×"; clr.title = "清除";
      w.querySelector(".dd-control").insertBefore(clr, w.querySelector(".dd-arrow"));
    }
    Array.from(values.querySelectorAll(".dd-chip i")).forEach(ic => {
      ic.addEventListener("mousedown", (ev) => {
        ev.stopPropagation(); ev.preventDefault();
        const val = ic.parentNode.dataset.val;
        Array.from(sel.options).forEach(o => { if (o.value === val) o.selected = false; });
        renderDropdown(id);
        sel.dispatchEvent(new Event("change", { bubbles: true }));
      });
    });
    if (clearable) {
      w.querySelector(".dd-clear").addEventListener("mousedown", (ev) => {
        ev.stopPropagation(); ev.preventDefault();
        Array.from(sel.options).forEach(o => { o.selected = false; });
        renderDropdown(id);
        sel.dispatchEvent(new Event("change", { bubbles: true }));
      });
    }
    renderDropdownList(id);
  }

  function renderDropdownList(id) {
    const sel = $(id), w = ddWrap(id);
    if (!sel || !w) return;
    const list = w.querySelector(".dd-list");
    if (!list) return;
    const search = w.querySelector(".dd-search");
    const q = search ? search.value.trim().toLowerCase() : "";
    const opts = Array.from(sel.options).filter(o => o.value !== "");
    const shown = opts.filter(o => !q || o.textContent.toLowerCase().includes(q));
    list.innerHTML = shown.length
      ? shown.map(o => '<div class="dd-opt' + (o.selected ? " dd-sel" : "") + '" data-val="' +
          o.value.replace(/"/g, "&quot;") + '">' + o.textContent + "</div>").join("")
      : '<div class="dd-empty">无匹配项</div>';
    Array.from(list.querySelectorAll(".dd-opt")).forEach(el => {
      el.addEventListener("mousedown", (ev) => {
        ev.preventDefault(); ev.stopPropagation();
        const val = el.dataset.val;
        if (sel.multiple) {
          Array.from(sel.options).forEach(o => { if (o.value === val) o.selected = !o.selected; });
          renderDropdown(id);
          sel.dispatchEvent(new Event("change", { bubbles: true }));
        } else {
          sel.value = val;
          renderDropdown(id);
          closeAllDropdowns();
          sel.dispatchEvent(new Event("change", { bubbles: true }));
        }
      });
    });
  }

  function enhanceDropdown(id) {
    const sel = $(id);
    if (!sel || sel.dataset.dd) return;
    sel.dataset.dd = "1";
    sel.classList.add("dd-native");
    const wrap = document.createElement("div");
    wrap.className = "dd"; wrap.id = "dd-" + id;
    wrap.innerHTML = '<div class="dd-control"><div class="dd-values"></div>' +
      '<span class="dd-arrow">▾</span></div>' +
      '<div class="dd-menu"><input class="dd-search" type="text" placeholder="搜索" autocomplete="off">' +
      '<div class="dd-list"></div></div>';
    sel.parentNode.insertBefore(wrap, sel.nextSibling);
    const control = wrap.querySelector(".dd-control");
    control.addEventListener("mousedown", (ev) => {
      ev.preventDefault(); ev.stopPropagation();
      const willOpen = !wrap.classList.contains("dd-open");
      closeAllDropdowns(willOpen ? wrap : null);
      if (willOpen) {
        const s = wrap.querySelector(".dd-search");
        if (s) s.value = "";
        renderDropdownList(id);
        wrap.classList.add("dd-open");
        if (s) setTimeout(() => s.focus(), 0);
      }
    });
    const search = wrap.querySelector(".dd-search");
    search.addEventListener("mousedown", (ev) => ev.stopPropagation());
    search.addEventListener("input", () => renderDropdownList(id));
    renderDropdown(id);
  }

  function enhanceAllDropdowns() { DD_IDS.forEach(enhanceDropdown); }

  /* ---------- 控件初始化 ---------- */
  function initControls() {
    function fillSelect(id, items, labelFn, multiple, valueFn) {
      const el = $(id);
      el.innerHTML = "";
      const ph = document.createElement("option");
      ph.value = ""; ph.textContent = el.dataset.placeholder || "请选择";
      ph.disabled = !multiple;
      if (!multiple) ph.selected = true;
      el.appendChild(ph);
      items.forEach(it => {
        const o = document.createElement("option");
        o.value = valueFn ? valueFn(it) : (labelFn ? labelFn(it) : it);
        o.textContent = labelFn ? labelFn(it) : it;
        el.appendChild(o);
      });
    }
    fillSelect("groups", CFG.groups,
      g => CFG.labels[g] + (CFG.focusGroups.includes(g) ? "（研究药物）" : "（对照）"), true, g => g);
    fillSelect("quarters", CFG.quarters, null, true);
    fillSelect("sex", CFG.sexes, null, false);
    fillSelect("age", CFG.ages, null, true);
    fillSelect("indication", CFG.inds, null, false);
    fillSelect("panel", Object.keys(CFG.panels).concat(["自定义 PT…", "事件簇"]), null, false);
    fillSelect("custom-pts", CFG.pts, null, true);
    fillSelect("trend-pair", [], null, false);
    fillSelect("sub-pts", [], null, true);

    $("metric").innerHTML = Object.entries(CFG.metricChoices).map(([k, v], i) =>
      '<label class="radio-inline"><input type="radio" name="metric" value="' + k + '"' + (i === 0 ? "" : "") + '> ' + v + "</label>").join("");
    $("header-meta").innerHTML = "数据版本：FAERS " + qRange(CFG.meta.synthetic_quarters || CFG.meta.quarters) +
      "<br>去重病例 " + fmtInt(CFG.meta.cases_kept) + " · 指标：ROR / PRR / IC（95% CI）";
    if (CFG.meta.synthetic_quarters && CFG.meta.real_quarters) {
      $("data-warn").style.display = "block";
      $("data-warn").textContent = "当前库同时含合成季度与真实季度；正式结论请只在时间范围里选择真实季度。";
    }
    $("custom-pt-search").style.display = "none";
    enhanceAllDropdowns();
  }
  function qRange(qs) {
    const q = (qs || "").split(",").filter(Boolean);
    if (!q.length) return "—";
    return q.length > 1 ? q[0] + "–" + q[q.length - 1] + "（" + q.length + " 个季度）" : q[0];
  }

  function populateTrendOptions(pts) {
    const opts = [];
    KEY.groups.forEach(g => pts.forEach(p => opts.push({ value: g + "||" + p, label: (CFG.labels[g] || g) + " – " + p })));
    trendOptions = opts;
    const el = $("trend-pair");
    el.innerHTML = '<option value="" disabled selected>请选择药物组–事件</option>' +
      opts.map(o => '<option value="' + o.value + '">' + o.label + "</option>").join("");
    renderDropdown("trend-pair");
  }
  function populateSubOptions() {
    const el = $("sub-pts");
    el.innerHTML = '<option value="" disabled>请选择亚组事件</option>' +
      subOptions.map(p => '<option value="' + p + '">' + p + "</option>").join("");
    renderDropdown("sub-pts");
  }

  function applyFilters() {
    const now = new Date().toTimeString().slice(0, 8);
    let groups = selectedValues("groups", false);
    let quarters = selectedValues("quarters", false);
    let seriousEl = document.querySelector('input[name="serious"]:checked');
    let serious = seriousEl ? seriousEl.value : null;
    let roles = selectedValues("roles", true);
    let panel = selectedValues("panel", true);
    let metricEl = document.querySelector('input[name="metric"]:checked');
    let metric = metricEl ? metricEl.value : null;
    let minA = $("min-a").value, topN = $("top-n").value;

    const defaulted = [];
    if (!groups.length) { groups = CFG.focusGroups.slice(); defaulted.push("药物组"); setMulti("groups", groups); }
    if (!quarters.length) { quarters = CFG.quarters.slice(); defaulted.push("时间范围"); setMulti("quarters", quarters); }
    if (!serious) { serious = "all"; defaulted.push("仅严重报告"); document.querySelector('input[name="serious"][value="all"]').checked = true; }
    if (!roles.length) { roles = ["PS"]; defaulted.push("药物角色"); $("roles").value = "PS"; renderDropdown("roles"); }
    if (!panel.length) { panel = "胃肠道"; defaulted.push("事件面板"); $("panel").value = "胃肠道"; renderDropdown("panel"); }
    else panel = panel[0];
    if (!metric) { metric = "ror"; defaulted.push("热图指标"); document.querySelector('input[name="metric"][value="ror"]').checked = true; }
    if (minA === "") { minA = "1"; defaulted.push("最少报告数 a"); $("min-a").value = "1"; }
    if (topN === "") { topN = "12"; defaulted.push("展示 PT 数"); $("top-n").value = "12"; }

    $("custom-pt-wrap").className = panel === "自定义 PT…" ? "" : "hidden";

    const rolesEff = roles[0] === "PS" ? ["PS", "SS"] : (roles[0] === "C" ? ["PS", "SS", "C"] : []);
    if (!groups.length || !quarters.length || !rolesEff.length || !panel || !metric) {
      KEY = null;
      $("n-cases").textContent = "尚未选择筛选条件（需选择药物组、时间范围、药物角色、事件面板和热图指标）";
      $("refresh-status").textContent = "";
      $("pending-hint").textContent = "请在左侧选择筛选条件后刷新。";
      ["trend-graph", "heat-graph", "sub-graph"].forEach(id => setGraph(id, "请先在左侧选择筛选条件"));
      $("table-empty").style.display = "flex";
      $("table-empty").textContent = "请先在左侧选择筛选条件";
      return;
    }
    const minAEff = Math.max(1, Math.floor(Number(minA) || 1));
    const topNEff = Math.max(3, Math.min(40, Math.floor(Number(topN) || 12)));
    KEY = {
      groups, quarters, sex: selectedValues("sex", true), age: selectedValues("age", false),
      indication: selectedValues("indication", true), serious: serious === "1" ? 1 : null,
      roles: rolesEff, panel, customPts: selectedValues("custom-pts", false),
      metric, min_a: minAEff, top_n: topNEff
    };
    const bg = bgIndices(KEY), dg = drugCaseCount(bg, KEY);
    let text = "当前人群队列：" + fmtInt(bgTotal) + " 个去重病例（含所选药物：" + fmtInt(dg) + "）";
    if (!bgTotal) text += "（人群为 0）";
    else if (!dg) text += "（所选药物无报告）";
    $("n-cases").textContent = text;
    $("refresh-status").textContent = "已刷新（" + now + "）";
    $("pending-hint").textContent = defaulted.length
      ? "提示：未选择的项已填充默认值：" + defaulted.join("、") + "；已选择的项保持不变（" + now + "）。"
      : "已应用筛选，右侧面板已自动刷新（" + now + "）。";

    const table = queryTable(bg, KEY);
    const pts = resolvePts(table, KEY, 1, topNEff);
    const fallbackPts = pts.length ? pts : Array.from(new Set(table.map(r => r.pt))).slice(0, topNEff);
    populateTrendOptions(fallbackPts);
    subOptions = pts;
    populateSubOptions();
    $("trend-pair").value = "";
    renderDropdown("trend-pair");
    selectedPair = null;
    $("pair-detail").textContent = "点击热图任一单元格，实时计算该药物-事件对的 2×2 列联表与 ROR / PRR / IC。";
    renderAll();
  }

  function setMulti(id, vals) {
    const s = new Set(vals);
    Array.from($(id).options).forEach(o => { o.selected = s.has(o.value); });
    renderDropdown(id);
  }

  function bindEvents() {
    document.addEventListener("mousedown", (ev) => {
      DD_IDS.forEach(id => {
        const w = ddWrap(id);
        if (w && w.classList.contains("dd-open") && !w.contains(ev.target)) w.classList.remove("dd-open");
      });
    });
    $("refresh-btn").addEventListener("click", applyFilters);
    $("panel").addEventListener("change", () => {
      $("custom-pt-wrap").className = $("panel").value === "自定义 PT…" ? "" : "hidden";
    });
    $("tabs").addEventListener("click", (ev) => {
      const btn = ev.target.closest(".dash-tab");
      if (!btn) return;
      activeTab = btn.dataset.tab;
      Array.from($("tabs").children).forEach(b => b.className = "dash-tab" + (b === btn ? " dash-tab--selected" : ""));
      ["trend", "heat", "sub", "table"].forEach(t => $("tab-" + t).className = "tab-panel" + (t === activeTab ? "" : " hidden"));
      if (KEY) renderAll();
      else ["trend-graph", "heat-graph", "sub-graph"].forEach(id => setGraph(id, "请先在左侧选择筛选条件"));
    });
    $("heat-graph").addEventListener("plotly_click", function (ev) {
      if (!ev.points || !ev.points.length) return;
      const p = ev.points[0];
      selectedPair = { pt: p.y, grp_label: p.x };
      renderPairDetail();
    });
    $("trend-pair").addEventListener("change", () => { if (KEY && activeTab === "trend") renderTrend(KEY, bgIndices(KEY)); });
    $("sub-pts").addEventListener("change", () => { if (KEY && activeTab === "sub") renderSub(KEY, bgIndices(KEY)); });
    $("trend-search-btn").addEventListener("click", () => { if (KEY && activeTab === "trend") renderTrend(KEY, bgIndices(KEY)); });
    $("sub-search-btn").addEventListener("click", () => { if (KEY && activeTab === "sub") renderSub(KEY, bgIndices(KEY)); });
    Array.from(document.querySelectorAll('input[name="sub-view"]')).forEach(el =>
      el.addEventListener("change", () => { if (KEY && activeTab === "sub") renderSub(KEY, bgIndices(KEY)); }));
    Array.from(document.querySelectorAll('input[name="table-filter"]')).forEach(el =>
      el.addEventListener("change", () => { if (KEY && activeTab === "table") renderTable(KEY, bgIndices(KEY)); }));
    $("download-btn").addEventListener("click", () => {
      if (!currentRows.length) return;
      const header = TABLE_COLS.map(c => '"' + TABLE_HEAD[c] + '"').join(",");
      const lines = currentRows.map(r => TABLE_COLS.map(c => {
        if (c === "drug") return '"' + (CFG.labels[r.grp] || r.grp) + '"';
        if (c === "pt") return '"' + r.pt + '"';
        if (c.startsWith("signal_")) return r[c] ? "●" : "";
        return isFinite(r[c]) ? Number(r[c]).toFixed(2) : "";
      }).join(","));
      const blob = new Blob(["\ufeff" + [header].concat(lines).join("\n")], { type: "text/csv;charset=utf-8" });
      const a = document.createElement("a");
      a.href = URL.createObjectURL(blob);
      a.download = "faers_signal_table_" + new Date().toISOString().slice(0, 10).replace(/-/g, "") + ".csv";
      a.click();
      URL.revokeObjectURL(a.href);
    });
  }

  async function boot() {
    try {
      const parts = ["summary_1.txt", "summary_2.txt", "summary_3.txt", "summary_4.txt", "summary_5.txt", "summary_6.txt", "summary_7.txt", "summary_8.txt", "summary_9.txt", "summary_10.txt", "summary_11.txt", "summary_12.txt"];
      const [cfgResp, ...dataResps] = await Promise.all([fetch("config.json"), ...parts.map(p => fetch(p))]);
      if (!cfgResp.ok || dataResps.some(r => !r.ok)) throw new Error("数据文件加载失败");
      Object.assign(CFG, await cfgResp.json());
      initConfig();
      initControls();
      parseData((await Promise.all(dataResps.map(r => r.text()))).join("\n"));
      bindEvents();
      setGraph("trend-graph", "请先在左侧选择筛选条件");
    } catch (e) {
      $("header-meta").textContent = "加载失败：" + e.message;
      $("pending-hint").textContent = "请确认 config.json 与 summary_1.txt ~ summary_12.txt 与本页面在同一目录。";
    }
  }
  boot();
})();
