"use strict";

const CODE_TO_GT = ["--", "AA", "CC", "GG", "TT", "AC", "AG", "AT", "CG", "CT", "GT", "II", "DD", "DI", "??"];
const KARS_ORDER = ["B", "W", "N", "C", "S", "E"];
const KARS_NAMES = {
  B: "Balkan / Thrace",
  W: "West",
  N: "North (Black Sea)",
  C: "Central",
  S: "South (Med.)",
  E: "East / SE",
};
const KARS_SHORT = {
  B: "Balkan",
  W: "West",
  N: "North",
  C: "Central",
  S: "South",
  E: "East / SE",
};
const KARS_LABEL_POS = {
  B: [41.52, 27.15],
  W: [38.75, 28.45],
  N: [41.02, 36.65],
  C: [38.88, 34.05],
  S: [37.02, 32.85],
  E: [38.92, 41.35],
};
const NUTS_LABEL_POS = {
  "Marmara": [40.42, 28.25],
  "Aegean": [38.35, 28.65],
  "Mediterranean": [37.08, 32.65],
  "Central Anatolia": [38.92, 34.05],
  "Black Sea": [41.05, 36.65],
  "Eastern Anatolia": [39.65, 41.75],
  "Southeastern Anatolia": [37.38, 39.85],
};
const NEIGHBOR_LABELS = [
  ["Greece", 39.4, 22.4],
  ["Bulgaria", 42.65, 25.3],
  ["Romania", 45.2, 25.2],
  ["N. Mac.", 41.6, 21.7],
  ["Albania", 41.1, 20.0],
  ["Bosnia", 44.0, 17.8],
  ["Serbia", 44.1, 20.9],
  ["Ukraine / Crimea", 45.2, 34.2],
  ["Georgia", 42.15, 43.4],
  ["Armenia", 40.3, 44.8],
  ["Azerbaijan", 40.35, 47.4],
  ["Iran", 36.8, 47.2],
  ["Iraq", 35.1, 43.0],
  ["Syria", 35.2, 38.4],
  ["Cyprus", 35.05, 33.2],
];
const DODE_COLORS = [
  "#7b5ea7", "#4ea1b5", "#d9a441", "#3e8878", "#4d74b2", "#7ca9d6",
  "#c96b88", "#8f6b47", "#d97a4a", "#2b6c8c", "#b84635", "#4c4c54",
];

const PALETTES = {
  terracotta: {
    name: "Terracotta",
    stops: [
      [0.0, [247, 241, 227]],
      [0.25, [242, 206, 152]],
      [0.5, [224, 138, 82]],
      [0.75, [186, 68, 40]],
      [1.0, [104, 20, 16]],
    ],
  },
  teal: {
    name: "Aegean",
    stops: [
      [0.0, [242, 246, 244]],
      [0.25, [175, 217, 210]],
      [0.5, [86, 164, 159]],
      [0.75, [35, 104, 121]],
      [1.0, [17, 46, 70]],
    ],
  },
};

const PGS_PALETTES = {
  terracotta: {
    name: "Blue–Red",
    stops: [
      [0.0, [34, 88, 138]],
      [0.25, [132, 176, 209]],
      [0.5, [246, 243, 235]],
      [0.75, [222, 138, 92]],
      [1.0, [154, 30, 26]],
    ],
  },
  teal: {
    name: "Plum–Teal",
    stops: [
      [0.0, [94, 50, 120]],
      [0.25, [178, 148, 200]],
      [0.5, [245, 244, 238]],
      [0.75, [104, 178, 168]],
      [1.0, [21, 79, 94]],
    ],
  },
};

// Albers Equal-Area Conic centered on Türkiye
const DEG = Math.PI / 180;
const PROJ = (() => {
  const phi0 = 39.0 * DEG;
  const lam0 = 35.2 * DEG;
  const phi1 = 36.5 * DEG;
  const phi2 = 41.5 * DEG;
  const n = 0.5 * (Math.sin(phi1) + Math.sin(phi2));
  const C = Math.cos(phi1) ** 2 + 2 * n * Math.sin(phi1);
  const rho0 = Math.sqrt(C - 2 * n * Math.sin(phi0)) / n;
  return {
    raw(lon, lat) {
      const th = n * (lon * DEG - lam0);
      const rho = Math.sqrt(Math.max(0, C - 2 * n * Math.sin(lat * DEG))) / n;
      return [rho * Math.sin(th), -(rho0 - rho * Math.cos(th))];
    },
    inv(x, y) {
      const yr = rho0 + y;
      const rho = Math.hypot(x, yr) * Math.sign(n);
      const th = Math.atan2(x, yr);
      const sinPhi = Math.max(-1, Math.min(1, (C - (rho * n) ** 2) / (2 * n)));
      return [(lam0 + th / n) / DEG, Math.asin(sinPhi) / DEG];
    },
  };
})();

const state = {
  meta: null,
  samples: [],
  provincesGeo: null,
  neighborsGeo: null,
  snp: null,
  gtCodes: [],       // numeric code 0..14 indexed by sample.i
  gtStrings: [],     // "CT", "TT", etc. indexed by sample.i
  gtColorMap: {},    // "CC" -> color
  mode: "allele",    // "allele" | "genotype" | "carrier"
  target: "T",       // "T" or "TT"
  layer: "surface",  // "surface" | "kars6" | "nuts7" | "prov81"
  sigmaKm: 125,
  minN: 2,
  showDots: true,
  showLabels: true,
  ancestral: false,
  autoScale: true,
  paletteKey: "terracotta",
  // filters
  basis: "all",      // "all" | "unmixed" | "conclusive"
  regions: new Set(), // empty = all
  group: "all",
  sex: "all",
  conf: "all",
  includeRel: true,
  // PGS mode (local only)
  viewMode: "snp",   // "snp" | "pgs"
  pgsData: null,
  pgsMap: new Map(),
  pgsCategory: "all", // "all" | "Physical" | "Coloration & Appearance" | "Psychiatric & Behavioral"
  pgsSampleCat: "all",
  pgsKey: "EYE",
  pgsScale: "z",     // "z" | "shrunk"
  pgsAdj: false,     // regress out top-10 G25 axes
  // UI
  groupSortByFreq: false,
  selectedId: null,
  view: { scale: 1, tx: 0, ty: 0, width: 800, height: 560, baseScale: 1, baseTx: 0, baseTy: 0 },
  scaleMin: 0,
  scaleMax: 1,
  filtered: [],
  presetMap: new Map(),
};

// Pure-static HTTP Range reader for compressed genotype & SNP index shards
const BASES = "ACGT";
const GT_TO_CODE = Object.fromEntries(CODE_TO_GT.map((g, i) => [g, i]));
const textDecoder = new TextDecoder("utf-8");

function makeLRU(maxEntries = 64) {
  const map = new Map();
  return {
    get(k) {
      if (!map.has(k)) return undefined;
      const v = map.get(k);
      map.delete(k);
      map.set(k, v);
      return v;
    },
    set(k, v) {
      if (map.has(k)) map.delete(k);
      else if (map.size >= maxEntries) map.delete(map.keys().next().value);
      map.set(k, v);
      return v;
    },
  };
}

function hweExactP(obsHets, obsHom1, obsHom2) {
  const obsHomc = Math.max(obsHom1, obsHom2);
  const obsHomr = Math.min(obsHom1, obsHom2);
  const rare = 2 * obsHomr + obsHets;
  const n = obsHets + obsHomc + obsHomr;
  if (n === 0 || rare === 0) return 1.0;
  const probs = new Float64Array(rare + 1);
  let mid = Math.floor((rare * (2 * n - rare)) / (2 * n));
  if ((rare & 1) !== (mid & 1)) mid++;
  let ch = mid, cr = (rare - mid) >> 1, cc = n - ch - cr;
  probs[mid] = 1.0;
  let total = 1.0;
  while (ch > 1) {
    probs[ch - 2] = (probs[ch] * ch * (ch - 1)) / (4 * (cr + 1) * (cc + 1));
    total += probs[ch - 2];
    cr++; cc++; ch -= 2;
  }
  ch = mid; cr = (rare - mid) >> 1; cc = n - ch - cr;
  while (ch <= rare - 2) {
    probs[ch + 2] = (probs[ch] * 4 * cr * cc) / ((ch + 2) * (ch + 1));
    total += probs[ch + 2];
    cr--; cc--; ch += 2;
  }
  const target = probs[obsHets] * (1 + 1e-12);
  let p = 0;
  for (let i = 0; i <= rare; i++) if (probs[i] <= target) p += probs[i];
  return Math.min(1, Math.max(0, p / total));
}

async function fetchRange(url, start, endInclusive) {
  const resp = await fetch(url, { headers: { Range: `bytes=${start}-${endInclusive}` } });
  if (resp.status === 206) return new Uint8Array(await resp.arrayBuffer());
  if (resp.status === 200) {
    const buf = await resp.arrayBuffer();
    return new Uint8Array(buf.slice(start, endInclusive + 1));
  }
  throw new Error(`HTTP ${resp.status} loading ${url}`);
}

async function inflateRaw(bytes) {
  if (typeof DecompressionStream === "undefined") {
    throw new Error("Your browser does not support DecompressionStream('deflate-raw'). Please use a modern Chrome, Firefox, Edge, or Safari (16.4+).");
  }
  const ds = new DecompressionStream("deflate-raw");
  const w = ds.writable.getWriter();
  w.write(bytes);
  w.close();
  return new Uint8Array(await new Response(ds.readable).arrayBuffer());
}

const staticStore = {
  gtView: null,
  nSnps: 0,
  nSamples: 0,
  gtBlockSize: 128,
  nGtBlocks: 0,
  rsDir: null,
  posDir: null,
  gtCache: makeLRU(48),
  rsCache: makeLRU(64),
  posCache: makeLRU(48),

  async loadDirs() {
    const [gtBuf, rsDir, posDir] = await Promise.all([
      fetch("./data/gt_dir.bin").then((r) => { if (!r.ok) throw new Error(`HTTP ${r.status} gt_dir.bin`); return r.arrayBuffer(); }),
      fetch("./data/rs_dir.json").then((r) => { if (!r.ok) throw new Error(`HTTP ${r.status} rs_dir.json`); return r.json(); }),
      fetch("./data/pos_dir.json").then((r) => { if (!r.ok) throw new Error(`HTTP ${r.status} pos_dir.json`); return r.json(); }),
    ]);
    this.gtView = new DataView(gtBuf);
    this.nSnps = this.gtView.getUint32(0, true);
    this.nSamples = this.gtView.getUint32(4, true);
    this.gtBlockSize = this.gtView.getUint32(8, true);
    this.nGtBlocks = this.gtView.getUint32(12, true);
    this.rsDir = rsDir;
    this.posDir = posDir;
  },

  _rsBlock(bi) {
    const hit = this.rsCache.get(bi);
    if (hit) return hit;
    const o0 = this.rsDir.offs[bi];
    const o1 = this.rsDir.offs[bi + 1];
    const p = fetchRange("./data/rs_idx.bin", o0, o1 - 1)
      .then(inflateRaw)
      .then((raw) => {
        const lines = textDecoder.decode(raw).split("\n");
        const out = [];
        for (let i = 0; i < lines.length; i++) {
          const line = lines[i];
          if (!line) continue;
          const parts = line.split("\t");
          out.push({ rsid: parts[0], rsid_l: parts[0].toLowerCase(), chrom: +parts[1], pos: +parts[2], idx: +parts[3] });
        }
        return out;
      });
    return this.rsCache.set(bi, p);
  },

  _posBlock(bi) {
    const hit = this.posCache.get(bi);
    if (hit) return hit;
    const o0 = this.posDir.offs[bi];
    const o1 = this.posDir.offs[bi + 1];
    const p = fetchRange("./data/pos_idx.bin", o0, o1 - 1)
      .then(inflateRaw)
      .then((raw) => {
        const lines = textDecoder.decode(raw).split("\n");
        const out = [];
        let pc = 0, pp = 0;
        for (let i = 0; i < lines.length; i++) {
          const line = lines[i];
          if (!line) continue;
          const parts = line.split("\t");
          const ch = +parts[0];
          const dp = +parts[1];
          const pos = ch === pc ? pp + dp : dp;
          pc = ch; pp = pos;
          out.push({ chrom: ch, pos, rsid: parts[2], idx: +parts[3] });
        }
        return out;
      });
    return this.posCache.set(bi, p);
  },

  _gtBlock(bi) {
    const hit = this.gtCache.get(bi);
    if (hit) return hit;
    const off = this.gtView.getUint32(16 + bi * 8, true);
    const packed = this.gtView.getUint32(20 + bi * 8, true);
    const sid = packed >>> 26;
    const clen = packed & ((1 << 26) - 1);
    const p = fetchRange(`./data/gt_${sid}.bin`, off, off + clen - 1).then(inflateRaw);
    return this.gtCache.set(bi, p);
  },

  _bisectRightStr(arr, target) {
    let lo = 0, hi = arr.length;
    while (lo < hi) {
      const mid = (lo + hi) >>> 1;
      if (arr[mid] <= target) lo = mid + 1;
      else hi = mid;
    }
    return lo;
  },

  _bisectRightPos(arr, chrom, pos) {
    let lo = 0, hi = arr.length;
    while (lo < hi) {
      const mid = (lo + hi) >>> 1;
      const [c, p] = arr[mid];
      if (c < chrom || (c === chrom && p <= pos)) lo = mid + 1;
      else hi = mid;
    }
    return lo;
  },

  async search(query, limit = 12) {
    const q = query.trim();
    if (!q) return [];
    const mr = q.match(/^(?:chr)?(\d{1,2})\s*:\s*([\d,]+)\s*[-–]\s*([\d,]+)$/i);
    if (mr) {
      const chrom = +mr[1];
      let p1 = +mr[2].replace(/,/g, "");
      let p2 = +mr[3].replace(/,/g, "");
      if (p1 > p2) [p1, p2] = [p2, p1];
      let bi = Math.max(0, this._bisectRightPos(this.posDir.first, chrom, p1) - 1);
      const out = [];
      for (let step = 0; step < 4 && bi < this.posDir.first.length && out.length < limit; step++, bi++) {
        const rows = await this._posBlock(bi);
        for (const r of rows) {
          if (r.chrom > chrom || (r.chrom === chrom && r.pos > p2)) return out;
          if (r.chrom === chrom && r.pos >= p1) {
            out.push(r);
            if (out.length >= limit) return out;
          }
        }
      }
      return out;
    }
    const mp = q.match(/^(?:chr)?(\d{1,2})\s*:\s*([\d,]+)$/i);
    if (mp) {
      const chrom = +mp[1];
      const pos = +mp[2].replace(/,/g, "");
      let bi = Math.max(0, this._bisectRightPos(this.posDir.first, chrom, pos) - 1);
      const out = [];
      for (let step = 0; step < 2 && bi < this.posDir.first.length && out.length < limit; step++, bi++) {
        const rows = await this._posBlock(bi);
        for (const r of rows) {
          if (r.chrom > chrom) return out;
          if (r.chrom === chrom && r.pos >= pos) {
            out.push(r);
            if (out.length >= limit) return out;
          }
        }
      }
      return out;
    }
    const ql = q.toLowerCase();
    if (ql.length < 3) return [];
    const hiStr = ql.slice(0, -1) + String.fromCharCode(ql.charCodeAt(ql.length - 1) + 1);
    let bi = Math.max(0, this._bisectRightStr(this.rsDir.keys, ql) - 1);
    const out = [];
    for (let step = 0; step < 3 && bi < this.rsDir.keys.length && out.length < limit * 2; step++, bi++) {
      if (step > 0 && this.rsDir.keys[bi] >= hiStr) break;
      const rows = await this._rsBlock(bi);
      for (const r of rows) {
        if (r.rsid_l >= hiStr) {
          out.sort((a, b) => a.rsid_l.length - b.rsid_l.length || (a.rsid_l < b.rsid_l ? -1 : 1));
          return out.slice(0, limit);
        }
        if (r.rsid_l.startsWith(ql)) out.push(r);
      }
    }
    out.sort((a, b) => a.rsid_l.length - b.rsid_l.length || (a.rsid_l < b.rsid_l ? -1 : 1));
    return out.slice(0, limit);
  },

  async lookup(query) {
    const q = query.trim();
    let hit = null;
    const mp = q.match(/^(?:chr)?(\d{1,2})\s*[:\-]\s*([\d,]+)$/i);
    if (mp) {
      const chrom = +mp[1];
      const pos = +mp[2].replace(/,/g, "");
      const bi0 = Math.max(0, this._bisectRightPos(this.posDir.first, chrom, pos) - 1);
      let startBi = bi0;
      while (startBi > 0 && this.posDir.first[startBi][0] === chrom && this.posDir.first[startBi][1] === pos) startBi--;
      const nearby = [];
      for (let bi = Math.max(0, startBi); bi <= Math.min(this.posDir.first.length - 1, bi0 + 1); bi++) {
        const rows = await this._posBlock(bi);
        for (const r of rows) {
          if (r.chrom === chrom && r.pos === pos && !hit) hit = r;
          if (r.chrom === chrom && Math.abs(r.pos - pos) <= 50000) {
            nearby.push({ ...r, dist_bp: Math.abs(r.pos - pos) });
          }
        }
      }
      if (!hit) {
        nearby.sort((a, b) => a.dist_bp - b.dist_bp);
        return { error: `SNP not found: ${q}`, suggestions: nearby.slice(0, 6) };
      }
    } else {
      const ql = q.toLowerCase();
      const bi = Math.max(0, this._bisectRightStr(this.rsDir.keys, ql) - 1);
      const rows = await this._rsBlock(bi);
      for (const r of rows) {
        if (r.rsid_l === ql) { hit = r; break; }
      }
      if (!hit) {
        const sug = await this.search(q, 8);
        return { error: `SNP not found: ${q}`, suggestions: sug };
      }
    }

    const bIdx = Math.floor(hit.idx / this.gtBlockSize);
    const inBlk = hit.idx % this.gtBlockSize;
    const raw = await this._gtBlock(bIdx);
    const n = this.nSamples;
    const rb2 = (n + 3) >> 2;
    const rb4 = (n + 1) >> 1;
    let p = 0;
    for (let r = 0; r < inBlk; r++) {
      const kind = (raw[p] >> 4) & 3;
      p += 1 + (kind === 1 ? 0 : kind === 0 ? rb2 : rb4);
    }
    const hdr = raw[p++];
    const kind = (hdr >> 4) & 3;
    const a0 = hdr & 3;
    const a1 = (hdr >> 2) & 3;
    const codes = new Uint8Array(n);
    const strs = new Array(n);
    const gtCounts = {};
    const alleleCounts = {};
    if (kind === 1) {
      const c = a0 + 1;
      const g = CODE_TO_GT[c];
      codes.fill(c);
      strs.fill(g);
      gtCounts[g] = n;
      alleleCounts[g[0]] = n * 2;
    } else if (kind === 0) {
      const b0 = BASES[a0], b1 = BASES[a1];
      const hetStr = b0 < b1 ? b0 + b1 : b1 + b0;
      const lut = [a0 + 1, GT_TO_CODE[hetStr], a1 + 1, 0];
      for (let s = 0; s < n; s++) {
        const byte = raw[p + (s >> 2)];
        const c = lut[(byte >> ((s & 3) * 2)) & 3];
        const g = CODE_TO_GT[c];
        codes[s] = c;
        strs[s] = g;
        if (c !== 0) {
          gtCounts[g] = (gtCounts[g] || 0) + 1;
          alleleCounts[g[0]] = (alleleCounts[g[0]] || 0) + 1;
          alleleCounts[g[1]] = (alleleCounts[g[1]] || 0) + 1;
        }
      }
    } else {
      for (let s = 0; s < n; s++) {
        const byte = raw[p + (s >> 1)];
        const c = (s & 1) ? (byte >> 4) : (byte & 0x0F);
        const g = CODE_TO_GT[c];
        codes[s] = c;
        strs[s] = g;
        if (c !== 0) {
          gtCounts[g] = (gtCounts[g] || 0) + 1;
          alleleCounts[g[0]] = (alleleCounts[g[0]] || 0) + 1;
          alleleCounts[g[1]] = (alleleCounts[g[1]] || 0) + 1;
        }
      }
    }
    const alleles = Object.keys(alleleCounts).sort((x, y) => alleleCounts[y] - alleleCounts[x] || (x < y ? -1 : 1));
    let hwe_p = null;
    if (alleles.length === 2) {
      const [s1, s2] = [...alleles].sort();
      hwe_p = hweExactP(gtCounts[s1 + s2] || 0, gtCounts[s1 + s1] || 0, gtCounts[s2 + s2] || 0);
    } else if (alleles.length === 1) {
      hwe_p = 1.0;
    }
    return {
      idx: hit.idx,
      rsid: hit.rsid,
      chrom: hit.chrom,
      pos: hit.pos,
      build: "GRCh37",
      called: Object.values(gtCounts).reduce((a, b) => a + b, 0),
      total: n,
      alleles,
      allele_counts: alleleCounts,
      gt_counts: gtCounts,
      hwe_p,
      _codes: codes,
      _strs: strs,
    };
  },
};

const $ = (id) => document.getElementById(id);

function fmtGt(gt) {
  return gt.length === 2 ? `${gt[0]};${gt[1]}` : gt;
}

function fmtPct(v, digits = 1) {
  if (v === null || v === undefined || Number.isNaN(v)) return "—";
  return `${(v * 100).toFixed(digits)}%`;
}

function fmtP(p) {
  if (p === null || p === undefined || Number.isNaN(p)) return "—";
  if (p < 0.0001) return p.toExponential(1);
  if (p < 0.01) return p.toFixed(4);
  return p.toFixed(3);
}

function fmtSD(v, digits = 2) {
  if (v === null || v === undefined || Number.isNaN(v)) return "—";
  const eps = 0.5 * Math.pow(10, -digits);
  if (Math.abs(v) < eps) return `${(0).toFixed(digits)} SD`;
  return `${v > 0 ? "+" : ""}${v.toFixed(digits)} SD`;
}

function normCDF(z) {
  return 0.5 * erfcApprox(-z / Math.SQRT2);
}

function ordinalPct(prob) {
  const n = Math.max(1, Math.min(99, Math.round(prob * 100)));
  const mod100 = n % 100;
  const suf = mod100 >= 11 && mod100 <= 13 ? "th" : n % 10 === 1 ? "st" : n % 10 === 2 ? "nd" : n % 10 === 3 ? "rd" : "th";
  return `${n}${suf}`;
}

function activePgsTrait() {
  return state.pgsMap.get(state.pgsKey) || (state.pgsData && state.pgsData.traits[0]) || null;
}

function pgsRawZ(trait, sIdx) {
  return state.pgsAdj ? trait.z_adj[sIdx] : trait.z_raw[sIdx];
}

const PGS_CAT_ORDER = [
  "Physical",
  "Coloration & Appearance",
  "Cognitive & Education",
  "Personality",
  "Psychiatric & Behavioral",
];
const PGS_CAT_SHORT = {
  all: "All",
  "Physical": "Physical",
  "Coloration & Appearance": "Coloration",
  "Cognitive & Education": "Cognitive",
  "Personality": "Personality",
  "Psychiatric & Behavioral": "Psychiatric",
};

function fmtSnpCount(n) {
  if (n >= 1e6) return `${(n / 1e6).toFixed(2)}M`;
  if (n >= 1000) return `${(n / 1e3).toFixed(1)}k`;
  return String(n);
}

function visiblePgsTraits(cat = state.pgsCategory) {
  if (!state.pgsData) return [];
  if (!cat || cat === "all") return state.pgsData.traits;
  return state.pgsData.traits.filter((t) => t.category === cat);
}

function meanTraitProbs(tr, sampleList) {
  if (!tr || !tr.probs || !sampleList || !sampleList.length) return null;
  const k = tr.probs.labels.length;
  const sums = new Array(k).fill(0);
  const vals = tr.probs.values;
  for (const s of sampleList) {
    const row = vals[s.i];
    if (!row) continue;
    for (let j = 0; j < k; j++) sums[j] += row[j];
  }
  const n = sampleList.length;
  return sums.map((v) => v / n);
}

function renderProbBarHtml(tr, probsArr) {
  if (!tr || !tr.probs || !probsArr) return "";
  const { labels, colors } = tr.probs;
  const segs = probsArr
    .map((p, i) => (p > 0.002 ? `<span style="width:${(p * 100).toFixed(1)}%;background:${colors[i]}" title="${esc(labels[i])}: ${(p * 100).toFixed(1)}%"></span>` : ""))
    .join("");
  const items = probsArr
    .map((p, i) => ({ p, pct: Math.round(p * 100), lbl: labels[i], col: colors[i] }))
    .filter((x) => x.pct > 0)
    .map((x) => `<span class="pgs-prob-item"><i class="pgs-prob-swatch" style="background:${x.col}"></i>${esc(x.lbl)} <strong>${x.pct}%</strong></span>`)
    .join("");
  return `
    <div class="pgs-prob-wrap">
      <div class="pgs-prob-bar">${segs}</div>
      <div class="pgs-prob-legend tabular">${items}</div>
    </div>`;
}

function pgsVal(trait, sIdx) {
  const z = pgsRawZ(trait, sIdx);
  return state.pgsScale === "shrunk" ? trait.r * z : z;
}

function bucketMeanCI(b) {
  if (!b || b.n <= 0) return [0, 0, 0, 0];
  const mean = b.k / b.n;
  const variance = Math.max(0, b.s2 / b.n - mean * mean);
  const sd = Math.sqrt(variance);
  const se = sd / Math.sqrt(b.n);
  return [mean, mean - 1.96 * se, mean + 1.96 * se, sd];
}

function wilsonCI(k, n, z = 1.96) {
  if (n <= 0) return [0, 0, 0];
  const p = k / n;
  const denom = 1 + (z * z) / n;
  const center = (p + (z * z) / (2 * n)) / denom;
  const half = (z * Math.sqrt((p * (1 - p) + (z * z) / (4 * n)) / n)) / denom;
  return [p, Math.max(0, center - half), Math.min(1, center + half)];
}

function erfcApprox(x) {
  const z = Math.abs(x);
  const t = 1 / (1 + 0.5 * z);
  const ans =
    t *
    Math.exp(
      -z * z - 1.26551223 +
      t * (1.00002368 + t * (0.37409196 + t * (0.09678418 + t * (-0.18628806 +
      t * (0.27886807 + t * (-1.13520398 + t * (1.48851587 + t * (-0.82215223 + t * 0.17087277))))))))
    );
  return x >= 0 ? ans : 2 - ans;
}

function pearsonR(xs, ys) {
  const n = xs.length;
  if (n < 5) return { r: NaN, p: NaN, n };
  let mx = 0, my = 0;
  for (let i = 0; i < n; i++) { mx += xs[i]; my += ys[i]; }
  mx /= n; my /= n;
  let num = 0, dx2 = 0, dy2 = 0;
  for (let i = 0; i < n; i++) {
    const dx = xs[i] - mx;
    const dy = ys[i] - my;
    num += dx * dy;
    dx2 += dx * dx;
    dy2 += dy * dy;
  }
  if (dx2 <= 0 || dy2 <= 0) return { r: 0, p: 1, n };
  const r = Math.max(-0.999999, Math.min(0.999999, num / Math.sqrt(dx2 * dy2)));
  const z = Math.abs(0.5 * Math.log((1 + r) / (1 - r))) * Math.sqrt(Math.max(1, n - 3));
  const p = erfcApprox(z / Math.SQRT2);
  return { r, p, n };
}

function activePalette() {
  return state.viewMode === "pgs" ? PGS_PALETTES[state.paletteKey] : PALETTES[state.paletteKey];
}

function interpColorRGB(t) {
  const clamped = Math.max(0, Math.min(1, t));
  const stops = activePalette().stops;
  for (let i = 0; i < stops.length - 1; i++) {
    const [t0, c0] = stops[i];
    const [t1, c1] = stops[i + 1];
    if (clamped >= t0 && clamped <= t1) {
      const f = (clamped - t0) / (t1 - t0);
      return [
        Math.round(c0[0] + (c1[0] - c0[0]) * f),
        Math.round(c0[1] + (c1[1] - c0[1]) * f),
        Math.round(c0[2] + (c1[2] - c0[2]) * f),
      ];
    }
  }
  return stops[stops.length - 1][1];
}

function valueToColor(val) {
  const span = Math.max(1e-6, state.scaleMax - state.scaleMin);
  const [r, g, b] = interpColorRGB((val - state.scaleMin) / span);
  return `rgb(${r},${g},${b})`;
}

function pgsDotColor(val, trait) {
  const lim = state.pgsScale === "shrunk" ? 2.2 * trait.r : 2.2;
  const t = (val + lim) / (2 * lim);
  const [r, g, b] = interpColorRGB(t);
  return `rgb(${r},${g},${b})`;
}

function buildGtColorMap(alleles, gtKeys) {
  const sortedAlleles = [...alleles].sort();
  const map = { "--": "#8d959e" };
  if (sortedAlleles.length === 2) {
    const [a1, a2] = sortedAlleles;
    map[a1 + a1] = "#2e64a3"; // steel blue
    map[a1 + a2] = "#e19d24"; // warm amber
    map[a2 + a2] = "#b82a2f"; // crimson
  } else if (sortedAlleles.length === 1) {
    map[sortedAlleles[0] + sortedAlleles[0]] = "#2e64a3";
  } else {
    const qual = ["#2e64a3", "#b82a2f", "#e19d24", "#2c8a68", "#7d4ea3", "#c95b8c", "#52796f", "#8d5b4c", "#4b5563", "#ca6702"];
    gtKeys.forEach((g, i) => { map[g] = qual[i % qual.length]; });
  }
  return map;
}

// Per-sample numerator & denominator for the active metric
function sampleStat(sIdx) {
  if (state.viewMode === "pgs") {
    const tr = activePgsTrait();
    if (!tr) return null;
    return [pgsVal(tr, sIdx), 1];
  }
  const gt = state.gtStrings[sIdx];
  if (!gt || gt === "--") return null;
  if (state.mode === "allele") {
    const k = (gt[0] === state.target ? 1 : 0) + (gt[1] === state.target ? 1 : 0);
    return [k, 2];
  }
  if (state.mode === "genotype") {
    return [gt === state.target ? 1 : 0, 1];
  }
  // carrier
  return [gt[0] === state.target || gt[1] === state.target ? 1 : 0, 1];
}

function metricLabel() {
  if (state.viewMode === "pgs") {
    const tr = activePgsTrait();
    const adjTxt = state.pgsAdj ? "G25-adj. " : "";
    const scTxt = state.pgsScale === "shrunk" ? "shrunk (r·z)" : "PGS (Z)";
    return `${tr ? tr.name : "PGS"} · ${adjTxt}${scTxt}`;
  }
  if (state.mode === "allele") return `Allele ${state.target} frequency`;
  if (state.mode === "genotype") return `Genotype ${fmtGt(state.target)} frequency`;
  return `${state.target}-carrier frequency`;
}

function getCoords(s) {
  return state.ancestral ? [s.alat, s.alon] : [s.lat, s.lon];
}

function project(lon, lat) {
  const [rx, ry] = PROJ.raw(lon, lat);
  const v = state.view;
  const x = (rx * v.baseScale + v.baseTx) * v.scale + v.tx;
  const y = (ry * v.baseScale + v.baseTy) * v.scale + v.ty;
  return [x, y];
}

function unproject(sx, sy) {
  const v = state.view;
  const bx = (sx - v.tx) / v.scale;
  const by = (sy - v.ty) / v.scale;
  const rx = (bx - v.baseTx) / v.baseScale;
  const ry = (by - v.baseTy) / v.baseScale;
  return PROJ.inv(rx, ry);
}

function computeBaseTransform() {
  const stage = $("map-stage");
  const w = Math.max(320, stage.clientWidth);
  const h = Math.max(260, stage.clientHeight);
  const bounds = state.ancestral
    ? { minLon: 17.5, maxLon: 49.6, minLat: 33.2, maxLat: 46.6 }
    : { minLon: 25.25, maxLon: 45.25, minLat: 35.45, maxLat: 42.55 };
  const corners = [
    PROJ.raw(bounds.minLon, bounds.minLat),
    PROJ.raw(bounds.maxLon, bounds.minLat),
    PROJ.raw(bounds.minLon, bounds.maxLat),
    PROJ.raw(bounds.maxLon, bounds.maxLat),
    PROJ.raw((bounds.minLon + bounds.maxLon) / 2, bounds.maxLat),
    PROJ.raw((bounds.minLon + bounds.maxLon) / 2, bounds.minLat),
  ];
  const minX = Math.min(...corners.map((c) => c[0]));
  const maxX = Math.max(...corners.map((c) => c[0]));
  const minY = Math.min(...corners.map((c) => c[1]));
  const maxY = Math.max(...corners.map((c) => c[1]));
  const padX = 28;
  const padTop = 58;
  const padBot = 36;
  const bs = Math.min((w - padX * 2) / (maxX - minX), (h - padTop - padBot) / (maxY - minY));
  state.view.width = w;
  state.view.height = h;
  state.view.baseScale = bs;
  state.view.baseTx = (w - (maxX + minX) * bs) / 2;
  state.view.baseTy = padTop + (h - padTop - padBot - (maxY + minY) * bs) / 2;
}

function resetZoom() {
  state.view.scale = 1;
  state.view.tx = 0;
  state.view.ty = 0;
}

function geomToPathD(geom, useBase = true) {
  const v = state.view;
  const pt = useBase
    ? (lon, lat) => {
        const [rx, ry] = PROJ.raw(lon, lat);
        return `${(rx * v.baseScale + v.baseTx).toFixed(1)},${(ry * v.baseScale + v.baseTy).toFixed(1)}`;
      }
    : (lon, lat) => {
        const [x, y] = project(lon, lat);
        return `${x.toFixed(1)},${y.toFixed(1)}`;
      };
  const ringD = (ring) => {
    let d = `M${pt(ring[0][0], ring[0][1])}`;
    for (let i = 1; i < ring.length; i++) d += `L${pt(ring[i][0], ring[i][1])}`;
    return d + "Z";
  };
  if (geom.type === "Polygon") return geom.coordinates.map(ringD).join("");
  return geom.coordinates.map((poly) => poly.map(ringD).join("")).join("");
}

function traceGeomCanvas(ctx, geom) {
  const traceRing = (ring) => {
    const [x0, y0] = project(ring[0][0], ring[0][1]);
    ctx.moveTo(x0, y0);
    for (let i = 1; i < ring.length; i++) {
      const [x, y] = project(ring[i][0], ring[i][1]);
      ctx.lineTo(x, y);
    }
    ctx.closePath();
  };
  if (geom.type === "Polygon") {
    geom.coordinates.forEach(traceRing);
  } else {
    geom.coordinates.forEach((p) => p.forEach(traceRing));
  }
}

function applyFilters() {
  state.filtered = state.samples.filter((s) => {
    if (state.basis === "unmixed" && s.gkey === "mixed") return false;
    if (state.basis === "conclusive" && !KARS_ORDER.includes(s.creg)) return false;
    if (state.regions.size > 0 && !state.regions.has(s.reg)) return false;
    if (state.group !== "all" && s.gkey !== state.group) return false;
    if (state.sex !== "all" && s.sex !== state.sex) return false;
    if (state.conf === "high" && s.conf !== "high") return false;
    if (state.conf === "high_med" && s.conf === "low") return false;
    if (!state.includeRel && s.rel) return false;
    return true;
  });
}

function aggregateBy(samples, keyFn) {
  const buckets = new Map();
  const trackSamples = state.viewMode === "pgs" && Boolean(activePgsTrait()?.probs);
  for (const s of samples) {
    const st = sampleStat(s.i);
    if (!st) continue;
    const key = keyFn(s);
    let b = buckets.get(key);
    if (!b) {
      b = { key, k: 0, denom: 0, s2: 0, n: 0, gts: {}, samples: trackSamples ? [] : null };
      buckets.set(key, b);
    }
    b.k += st[0];
    b.denom += st[1];
    b.s2 += st[0] * st[0];
    b.n += 1;
    if (trackSamples) b.samples.push(s);
    if (state.viewMode === "snp") {
      const gt = state.gtStrings[s.i];
      b.gts[gt] = (b.gts[gt] || 0) + 1;
    }
  }
  return buckets;
}

function computeScaleRange(agg) {
  if (state.viewMode === "pgs") {
    const tr = activePgsTrait();
    const fixedLim = state.pgsScale === "shrunk" ? Math.max(0.15, Math.ceil((tr ? tr.r * 1.5 : 0.4) * 20) / 20) : 1.0;
    if (!state.autoScale) {
      state.scaleMin = -fixedLim;
      state.scaleMax = fixedLim;
      return;
    }
    const vals = [];
    if (state.layer === "surface") {
      const rAgg = aggregateBy(state.filtered, (s) => s.reg);
      for (const b of rAgg.values()) if (b.n >= 3) vals.push(Math.abs(b.k / b.n));
      const pAgg = aggregateBy(state.filtered, (s) => s.prov);
      for (const b of pAgg.values()) if (b.n >= 6) vals.push(Math.abs(b.k / b.n));
    } else {
      const thresh = state.layer === "prov81" ? state.minN : 1;
      for (const b of agg.values()) if (b.n >= thresh) vals.push(Math.abs(b.k / b.n));
    }
    const minLim = state.pgsScale === "shrunk" ? 0.12 : 0.35;
    const rawMax = vals.length ? Math.max(...vals) * 1.18 : minLim;
    const step = state.pgsScale === "shrunk" ? 0.05 : 0.1;
    const lim = Math.max(minLim, Math.ceil(rawMax / step) * step);
    state.scaleMin = -lim;
    state.scaleMax = lim;
    return;
  }
  if (!state.autoScale) {
    state.scaleMin = 0;
    state.scaleMax = 1;
    return;
  }
  const vals = [];
  if (state.layer === "surface") {
    const rAgg = aggregateBy(state.filtered, (s) => s.reg);
    for (const b of rAgg.values()) {
      if (b.n >= 3) vals.push(b.k / b.denom);
    }
    // Expand slightly toward province extremes with decent n so gradients shine
    const pAgg = aggregateBy(state.filtered, (s) => s.prov);
    for (const b of pAgg.values()) {
      if (b.n >= 6) vals.push(b.k / b.denom);
    }
  } else {
    const thresh = state.layer === "prov81" ? state.minN : 1;
    for (const b of agg.values()) {
      if (b.n >= thresh) vals.push(b.k / b.denom);
    }
  }
  if (!vals.length) {
    state.scaleMin = 0;
    state.scaleMax = 1;
    return;
  }
  let lo = Math.min(...vals);
  let hi = Math.max(...vals);
  const pad = Math.max(0.04, (hi - lo) * 0.14);
  lo = Math.max(0, Math.floor((lo - pad) * 20) / 20);
  hi = Math.min(1, Math.ceil((hi + pad) * 20) / 20);
  if (hi - lo < 0.08) {
    const mid = (lo + hi) / 2;
    lo = Math.max(0, mid - 0.05);
    hi = Math.min(1, mid + 0.05);
  }
  state.scaleMin = lo;
  state.scaleMax = hi;
}

function renderSurfaceCanvas(targetCanvas = $("surface-canvas"), forExport = false, exportDpr = 1) {
  const { width, height } = state.view;
  const ctx = targetCanvas.getContext("2d");
  const dpr = Math.min(window.devicePixelRatio || 1, 2);
  if (!forExport) {
    if (targetCanvas.width !== Math.round(width * dpr) || targetCanvas.height !== Math.round(height * dpr)) {
      targetCanvas.width = Math.round(width * dpr);
      targetCanvas.height = Math.round(height * dpr);
    }
    targetCanvas.style.transform = "";
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, width, height);
    // Draw muted neighbor landmass base under the surface when in broader ancestral mode
    if (state.ancestral && state.layer === "surface") {
      ctx.fillStyle = "#e9e5dc";
      for (const f of state.neighborsGeo.features) {
        if (f.properties.name === "Turkey") continue;
        ctx.beginPath();
        traceGeomCanvas(ctx, f.geometry);
        ctx.fill();
      }
    }
  }
  if (state.layer !== "surface" || state.filtered.length === 0) return;

  // Prepare sample positions in km around (39°N, 35.2°E)
  const cosRef = Math.cos(39.0 * DEG);
  const pts = [];
  for (const s of state.filtered) {
    const st = sampleStat(s.i);
    if (!st) continue;
    const [lat, lon] = getCoords(s);
    pts.push(lon * 111.32 * cosRef, lat * 110.57, st[0], st[1]);
  }
  if (!pts.length) return;

  const step = forExport ? 2 : 3;
  const gw = Math.ceil(width / step);
  const gh = Math.ceil(height / step);
  const off = document.createElement("canvas");
  off.width = gw;
  off.height = gh;
  const octx = off.getContext("2d");
  const img = octx.createImageData(gw, gh);
  const data = img.data;

  const invTwoSig2 = 1.0 / (2.0 * state.sigmaKm * state.sigmaKm);
  const span = Math.max(1e-6, state.scaleMax - state.scaleMin);
  const nPts = pts.length;
  const ancestral = state.ancestral;

  for (let gy = 0; gy < gh; gy++) {
    const sy = (gy + 0.5) * step;
    for (let gx = 0; gx < gw; gx++) {
      const sx = (gx + 0.5) * step;
      const [lon, lat] = unproject(sx, sy);
      if (lon < 12 || lon > 56 || lat < 29 || lat > 50) continue;
      const px = lon * 111.32 * cosRef;
      const py = lat * 110.57;
      let num = 0;
      let den = 0;
      let wEff = 0;
      for (let i = 0; i < nPts; i += 4) {
        const dx = px - pts[i];
        const dy = py - pts[i + 1];
        const d2 = dx * dx + dy * dy;
        if (d2 > state.sigmaKm * state.sigmaKm * 9) continue;
        const w = Math.exp(-d2 * invTwoSig2);
        num += w * pts[i + 2];
        den += w * pts[i + 3];
        wEff += w;
      }
      if (den <= 1e-6) continue;
      const freq = num / den;
      const [r, g, b] = interpColorRGB((freq - state.scaleMin) / span);
      const offIdx = (gy * gw + gx) * 4;
      data[offIdx] = r;
      data[offIdx + 1] = g;
      data[offIdx + 2] = b;
      const alpha = ancestral
        ? Math.round(220 * Math.min(1, wEff / 0.85))
        : Math.round(238 * Math.min(1, 0.35 + wEff / 0.9));
      data[offIdx + 3] = alpha;
    }
  }
  octx.putImageData(img, 0, 0);

  ctx.save();
  if (forExport) ctx.setTransform(exportDpr, 0, 0, exportDpr, 0, 0);
  if (!state.ancestral) {
    ctx.beginPath();
    for (const f of state.provincesGeo.features) {
      traceGeomCanvas(ctx, f.geometry);
    }
    ctx.clip();
  } else {
    ctx.beginPath();
    for (const f of state.neighborsGeo.features) {
      traceGeomCanvas(ctx, f.geometry);
    }
    ctx.clip();
  }
  ctx.imageSmoothingEnabled = true;
  ctx.imageSmoothingQuality = "high";
  ctx.drawImage(off, 0, 0, width, height);
  ctx.restore();
}

function getActiveAggregation() {
  if (state.layer === "kars6") return aggregateBy(state.filtered, (s) => s.reg);
  if (state.layer === "nuts7") return aggregateBy(state.filtered, (s) => s.nuts);
  return aggregateBy(state.filtered, (s) => s.prov);
}

function renderMapSVG() {
  if (!state.provincesGeo) return;
  if (state.viewMode === "snp" && !state.snp) return;
  if (state.viewMode === "pgs" && !activePgsTrait()) return;
  const svg = $("map-svg");
  const { width, height, scale, tx, ty } = state.view;
  svg.setAttribute("viewBox", `0 0 ${width} ${height}`);

  const agg = getActiveAggregation();
  computeScaleRange(agg);
  renderLegend();
  renderSurfaceCanvas();

  const NS = "http://www.w3.org/2000/svg";
  const el = (tag, attrs = {}, parent = null) => {
    const node = document.createElementNS(NS, tag);
    for (const [k, v] of Object.entries(attrs)) node.setAttribute(k, v);
    if (parent) parent.appendChild(node);
    return node;
  };

  svg.innerHTML = "";
  const defs = el("defs", {}, svg);
  const pat = el("pattern", { id: "sparse-hatch", width: 6, height: 6, patternUnits: "userSpaceOnUse", patternTransform: "rotate(45)" }, defs);
  el("rect", { width: 6, height: 6, fill: "#ece8df" }, pat);
  el("line", { x1: 0, y1: 0, x2: 0, y2: 6, stroke: "#c4bdb0", "stroke-width": 1.6 }, pat);

  const rootG = el("g", { id: "map-transform-group", transform: `translate(${tx.toFixed(2)},${ty.toFixed(2)}) scale(${scale.toFixed(4)})` }, svg);

  // Neighboring countries
  const nbG = el("g", {}, rootG);
  const nbFill = state.ancestral && state.layer === "surface" ? "none" : "";
  for (const f of state.neighborsGeo.features) {
    if (f.properties.name === "Turkey") continue;
    const attrs = {
      class: "neighbor-poly",
      d: geomToPathD(f.geometry, true),
    };
    if (nbFill) attrs.style = "fill:none";
    el("path", attrs, nbG);
  }

  // Country text cues
  if (state.showLabels) {
    const nblG = el("g", {}, rootG);
    for (const [name, lat, lon] of NEIGHBOR_LABELS) {
      const [rx, ry] = PROJ.raw(lon, lat);
      const bx = rx * state.view.baseScale + state.view.baseTx;
      const by = ry * state.view.baseScale + state.view.baseTy;
      const t = el("text", { class: "neighbor-label", x: bx.toFixed(1), y: by.toFixed(1), "font-size": (9.5 / Math.sqrt(scale)).toFixed(1) }, nblG);
      t.textContent = name;
    }
  }

  // Turkey 81 provinces
  const trG = el("g", {}, rootG);
  for (const f of state.provincesGeo.features) {
    const p = f.properties;
    let fill = "rgba(247, 244, 236, 0.14)";
    let stroke = "rgba(25, 33, 41, 0.28)";
    let sw = "0.55px";

    if (state.layer === "surface") {
      fill = state.filtered.length ? "rgba(255,255,255,0.001)" : "#ebe7de";
      stroke = "rgba(25, 33, 41, 0.30)";
      sw = "0.55px";
    } else if (state.layer === "kars6") {
      const b = agg.get(p.kars_region);
      fill = b && b.n > 0 ? valueToColor(b.k / b.denom) : "url(#sparse-hatch)";
      stroke = "rgba(255, 255, 255, 0.36)";
      sw = "0.55px";
    } else if (state.layer === "nuts7") {
      const b = agg.get(p.nuts_region);
      fill = b && b.n > 0 ? valueToColor(b.k / b.denom) : "url(#sparse-hatch)";
      stroke = "rgba(255, 255, 255, 0.36)";
      sw = "0.55px";
    } else {
      const b = agg.get(p.id);
      fill = b && b.n >= state.minN ? valueToColor(b.k / b.denom) : "url(#sparse-hatch)";
      stroke = "rgba(25, 33, 41, 0.38)";
      sw = "0.65px";
    }

    const path = el("path", {
      class: "tr-poly",
      d: geomToPathD(f.geometry, true),
      fill,
      stroke,
      "stroke-width": sw,
      "data-prov": p.id,
      "data-kreg": p.kars_region,
      "data-nuts": p.nuts_region,
    }, trG);
    path.addEventListener("pointermove", (ev) => showAreaTooltip(ev, p, agg));
    path.addEventListener("pointerleave", hideTooltip);
    path.addEventListener("click", (ev) => {
      if (didDrag) return;
      ev.stopPropagation();
      if (state.layer === "kars6") {
        toggleRegionFilter(p.kars_region);
      }
    });
  }

  // Outer Turkey coastline stroke
  const turkeyOutline = state.neighborsGeo.features.find((f) => f.properties.name === "Turkey");
  if (turkeyOutline) {
    el("path", { class: "tr-outline-border", d: geomToPathD(turkeyOutline.geometry, true) }, rootG);
  }

  // Sample dots
  if (state.showDots) {
    const dotG = el("g", {}, rootG);
    const invS = 1 / Math.pow(scale, 0.68);
    // Draw inferred dots first, conclusive dots on top, selected dot last
    const ordered = [...state.filtered].sort((a, b) => {
      if (a.id === state.selectedId) return 1;
      if (b.id === state.selectedId) return -1;
      const ac = KARS_ORDER.includes(a.creg) ? 1 : 0;
      const bc = KARS_ORDER.includes(b.creg) ? 1 : 0;
      return ac - bc;
    });
    const trActive = state.viewMode === "pgs" ? activePgsTrait() : null;
    for (const s of ordered) {
      const gt = state.gtStrings[s.i];
      const [lat, lon] = getCoords(s);
      const [rx, ry] = PROJ.raw(lon, lat);
      const bx = rx * state.view.baseScale + state.view.baseTx;
      const by = ry * state.view.baseScale + state.view.baseTy;
      const isConc = KARS_ORDER.includes(s.creg);
      const isSel = s.id === state.selectedId;
      const st = sampleStat(s.i);
      const matchesTarget =
        state.viewMode === "pgs" || state.mode === "allele"
          ? true
          : st && st[0] > 0;
      const r = (isSel ? 6.2 : isConc ? 3.55 : 2.95) * invS;
      const opacity = isSel ? 1 : matchesTarget ? (isConc ? 0.94 : 0.78) : 0.28;
      const dotFill = state.viewMode === "pgs" && trActive
        ? pgsDotColor(pgsVal(trActive, s.i), trActive)
        : (state.gtColorMap[gt] || "#666");

      if (isSel) {
        el("circle", { class: "focus-halo", cx: bx.toFixed(1), cy: by.toFixed(1), r: (r + 3.4 * invS).toFixed(2), "stroke-width": (2 * invS).toFixed(2) }, dotG);
      }
      const c = el("circle", {
        class: `sample-dot${isSel ? " selected" : ""}`,
        cx: bx.toFixed(1),
        cy: by.toFixed(1),
        r: r.toFixed(2),
        fill: dotFill,
        "fill-opacity": opacity,
        stroke: isConc ? "#151c24" : "rgba(255,255,255,0.92)",
        "stroke-width": (isConc ? 1.1 : 0.7) * invS,
      }, dotG);
      c.addEventListener("pointermove", (ev) => {
        ev.stopPropagation();
        showSampleTooltip(ev, s);
      });
      c.addEventListener("pointerleave", hideTooltip);
      c.addEventListener("click", (ev) => {
        if (didDrag) return;
        ev.stopPropagation();
        selectSample(s.id, true);
      });
    }
  }

  // Labels & region summary badges
  if (state.showLabels) {
    const lblG = el("g", {}, rootG);
    const invS = 1 / scale;
    if (state.layer === "prov81" || (state.layer === "surface" && scale >= 2.2)) {
      for (const f of state.provincesGeo.features) {
        const p = f.properties;
        const [rx, ry] = PROJ.raw(p.lon, p.lat);
        const bx = rx * state.view.baseScale + state.view.baseTx;
        const by = ry * state.view.baseScale + state.view.baseTy;
        const t = el("text", {
          class: "prov-label",
          x: bx.toFixed(1),
          y: by.toFixed(1),
          transform: `translate(${bx.toFixed(1)},${by.toFixed(1)}) scale(${invS.toFixed(4)}) translate(${(-bx).toFixed(1)},${(-by).toFixed(1)})`,
        }, lblG);
        t.textContent = p.name;
      }
    } else if (!state.ancestral) {
      const isNuts = state.layer === "nuts7";
      const rAgg = aggregateBy(state.filtered, (s) => (isNuts ? s.nuts : s.reg));
      const coordsMap = isNuts ? NUTS_LABEL_POS : KARS_LABEL_POS;
      for (const [key, [lat, lon]] of Object.entries(coordsMap)) {
        const b = rAgg.get(key);
        const title = isNuts ? key : `TR-${key} · ${KARS_SHORT[key]}`;
        const valText =
          b && b.n > 0
            ? state.viewMode === "pgs"
              ? `${fmtSD(b.k / b.n, 2)} (n=${b.n})`
              : `${fmtPct(b.k / b.denom, 1)} (n=${b.n})`
            : "n=0";
        const [rx, ry] = PROJ.raw(lon, lat);
        const bx = rx * state.view.baseScale + state.view.baseTx;
        const by = ry * state.view.baseScale + state.view.baseTy;
        const g = el("g", {
          class: "region-badge",
          transform: `translate(${bx.toFixed(1)},${by.toFixed(1)}) scale(${invS.toFixed(4)})`,
        }, lblG);
        const bw = Math.max(88, Math.max(title.length, valText.length) * 5.9 + 16);
        el("rect", { x: (-bw / 2).toFixed(1), y: -15, width: bw.toFixed(1), height: 30 }, g);
        const t1 = el("text", { class: "rb-name", x: 0, y: -3 }, g);
        t1.textContent = title;
        const t2 = el("text", { class: "rb-val", x: 0, y: 10 }, g);
        t2.textContent = valText;
      }
    }
  }

  // Banner copy
  $("banner-metric").textContent =
    state.viewMode === "pgs"
      ? metricLabel()
      : `${state.snp.rsid} · ${metricLabel()}`;
  const layerDesc =
    state.layer === "surface"
      ? `Gaussian kernel (σ = ${state.sigmaKm} km)`
      : state.layer === "kars6"
      ? "Kars et al. 6 macro-regions"
      : state.layer === "nuts7"
      ? "7 Turkish geographic regions"
      : `81 provinces (min n = ${state.minN})`;
  const frameDesc = state.ancestral ? " · Broader ancestral view" : "";
  $("banner-scope").textContent = `n = ${state.filtered.length} / ${state.meta.n_samples} samples · ${layerDesc}${frameDesc}`;
}

function positionTooltip(ev) {
  const tt = $("tooltip");
  const rect = $("map-stage").getBoundingClientRect();
  const x = ev.clientX - rect.left;
  const y = ev.clientY - rect.top;
  const tw = tt.offsetWidth || 240;
  const th = tt.offsetHeight || 120;
  const left = x + 14 + tw > rect.width - 8 ? Math.max(8, x - tw - 14) : x + 14;
  const top = y + 14 + th > rect.height - 8 ? Math.max(8, y - th - 14) : y + 14;
  tt.style.left = `${left}px`;
  tt.style.top = `${top}px`;
}

function showAreaTooltip(ev, prop, agg) {
  const tt = $("tooltip");
  const key = state.layer === "kars6" ? prop.kars_region : state.layer === "nuts7" ? prop.nuts_region : prop.id;
  const b = agg.get(key);
  const title =
    state.layer === "kars6"
      ? `TR-${prop.kars_region} · ${KARS_NAMES[prop.kars_region]}`
      : state.layer === "nuts7"
      ? prop.nuts_region
      : prop.name;
  const sub =
    state.layer === "kars6"
      ? `Includes ${prop.name} · Click to toggle filter`
      : state.layer === "nuts7"
      ? `Includes ${prop.name} · TR-${prop.kars_region}`
      : `${prop.nuts_region} · TR-${prop.kars_region}`;

  let body = `<div class="tt-head"><span class="tt-title">${esc(title)}</span></div><div class="tt-sub">${esc(sub)}</div>`;
  if (!b || b.n === 0) {
    body += `<div class="tt-row"><span>Samples</span><strong>0</strong></div>`;
  } else if (state.viewMode === "pgs") {
    const tr = activePgsTrait();
    const [mean, lo, hi, sd] = bucketMeanCI(b);
    const meanZ = state.pgsScale === "shrunk" ? mean / tr.r : mean;
    const shr = tr.r * meanZ;
    const areaProbs = tr.probs && b.samples ? meanTraitProbs(tr, b.samples) : null;
    const probRow = areaProbs
      ? `<div class="tt-div"></div><div class="tt-sub" style="margin:0">${esc(tr.probs.kind)}: ${areaProbs
          .map((p, i) => `${tr.probs.labels[i]} ${Math.round(p * 100)}%`)
          .join(" · ")}</div>`
      : "";
    body += `
      <div class="tt-row"><span>${esc(tr.name)} (${state.pgsScale === "shrunk" ? "shrunk" : "Z"})</span><strong>${fmtSD(mean, 2)}</strong></div>
      <div class="tt-row"><span>95% CI of mean</span><strong>${fmtSD(lo, 2)} to ${fmtSD(hi, 2)}</strong></div>
      <div class="tt-row"><span>Within-area SD</span><strong>${sd.toFixed(2)} SD (n = ${b.n})</strong></div>
      <div class="tt-row"><span>Shrunk expected (r·z)</span><strong>${fmtSD(shr, 2)} (${ordinalPct(normCDF(shr))})</strong></div>
      ${probRow}`;
  } else {
    const [p, lo, hi] = wilsonCI(b.k, b.denom);
    const unit = state.mode === "allele" ? "alleles" : "samples";
    body += `
      <div class="tt-row"><span>${esc(metricLabel())}</span><strong>${fmtPct(p, 1)}</strong></div>
      <div class="tt-row"><span>Counts</span><strong>${b.k} / ${b.denom} ${unit}</strong></div>
      <div class="tt-row"><span>95% Wilson CI</span><strong>${fmtPct(lo, 1)} – ${fmtPct(hi, 1)}</strong></div>
      <div class="tt-row"><span>Samples in area</span><strong>n = ${b.n}</strong></div>
      <div class="tt-div"></div>
      <div class="tt-stack">${Object.keys(state.gtColorMap)
        .filter((g) => b.gts[g])
        .map((g) => `<span style="width:${(100 * b.gts[g]) / b.n}%;background:${state.gtColorMap[g]}"></span>`)
        .join("")}</div>
      <div class="tt-sub" style="margin:0">${Object.keys(state.gtColorMap)
        .filter((g) => b.gts[g])
        .map((g) => `${fmtGt(g)}: ${b.gts[g]}`)
        .join(" · ")}</div>`;
  }
  tt.innerHTML = body;
  tt.classList.remove("hidden");
  positionTooltip(ev);
}

function showSampleTooltip(ev, s) {
  const tt = $("tooltip");
  const isConc = KARS_ORDER.includes(s.creg);
  const regText = isConc
    ? (s.reg === s.creg ? `${s.pid} (conclusive TR-${s.creg})` : `${s.pid} (TR-${s.creg} → genetic TR-${s.reg})`)
    : `${s.pid ? s.pid + " · " : ""}inferred TR-${s.reg}`;
  const o0 = s.oracles[0];
  let pillHtml = "";
  let extraPgs = "";
  if (state.viewMode === "pgs") {
    const tr = activePgsTrait();
    const z = pgsRawZ(tr, s.i);
    const v = pgsVal(tr, s.i);
    const shr = tr.r * z;
    const pLo = ordinalPct(normCDF(shr - tr.half_iqr_sd));
    const pHi = ordinalPct(normCDF(shr + tr.half_iqr_sd));
    const textCol = Math.abs(z) < 0.85 ? "#192129" : "#fff";
    pillHtml = `<span class="tt-pill" style="background:${pgsDotColor(v, tr)};color:${textCol}">${fmtSD(v, 2)}</span>`;
    const sampleProbs = tr.probs ? tr.probs.values[s.i] : null;
    const probLine = sampleProbs
      ? `<div class="tt-row"><span>${esc(tr.short)} probs</span><strong>${sampleProbs
          .map((p, i) => ({ pct: Math.round(p * 100), lbl: tr.probs.labels[i] }))
          .filter((x) => x.pct > 0)
          .map((x) => `${x.lbl} ${x.pct}%`)
          .join(" · ")}</strong></div>`
      : "";
    extraPgs = `
      <div class="tt-row"><span>${esc(tr.short)} Z / Shrunk</span><strong>${fmtSD(z, 2)} / ${fmtSD(shr, 2)} (${ordinalPct(normCDF(shr))})</strong></div>
      <div class="tt-row"><span>50% expected range</span><strong>${pLo}–${pHi}</strong></div>
      ${probLine}`;
  } else {
    const gt = state.gtStrings[s.i];
    const color = state.gtColorMap[gt] || "#555";
    pillHtml = `<span class="tt-pill" style="background:${color}">${fmtGt(gt)}</span>`;
  }
  tt.innerHTML = `
    <div class="tt-head">
      <span class="tt-title">${esc(s.id)}</span>
      ${pillHtml}
    </div>
    <div class="tt-sub">${esc(s.grp)} · ${esc(regText)}</div>
    ${extraPgs}
    <div class="tt-row"><span>Province</span><strong>${esc(s.prov_name)} (${s.conf})</strong></div>
    ${s.sex ? `<div class="tt-row"><span>Sex / mtDNA</span><strong>${esc(s.sex)}${s.mt ? " · " + esc(s.mt) : ""}</strong></div>` : ""}
    ${s.ydna ? `<div class="tt-row"><span>Y-DNA</span><strong>${esc(s.yfull || s.ydna)}</strong></div>` : ""}
    <div class="tt-div"></div>
    <div class="tt-row"><span>#1 Moriopoulos</span><strong>${s.d1[2].toFixed(4)}</strong></div>
    <div class="tt-sub" style="margin-bottom:3px">${esc(s.d1[0])}</div>
    ${o0 ? `<div class="tt-sub" style="margin:0">2-way (${o0[4].toFixed(4)}): ${o0[1]}% ${esc(o0[0])} + ${o0[3]}% ${esc(o0[2])}</div>` : ""}
    <div class="tt-sub" style="margin:4px 0 0;color:#9ea9b5">Click dot for full profile</div>`;
  tt.classList.remove("hidden");
  positionTooltip(ev);
}

function hideTooltip() {
  $("tooltip").classList.add("hidden");
}

function renderLegend() {
  $("legend-title").textContent = metricLabel();
  const isPgs = state.viewMode === "pgs";
  $("legend-range-tag").textContent = state.autoScale ? "auto" : (isPgs ? "fixed" : "0–100%");
  const stops = activePalette().stops
    .map(([t, [r, g, b]]) => `rgb(${r},${g},${b}) ${(t * 100).toFixed(0)}%`)
    .join(", ");
  $("legend-bar").style.background = `linear-gradient(90deg, ${stops})`;
  if (isPgs) {
    $("tick-min").textContent = fmtSD(state.scaleMin, 2);
    $("tick-mid").textContent = "0.00 SD";
    $("tick-max").textContent = fmtSD(state.scaleMax, 2);
  } else {
    $("tick-min").textContent = fmtPct(state.scaleMin, 0);
    $("tick-mid").textContent = fmtPct((state.scaleMin + state.scaleMax) / 2, 0);
    $("tick-max").textContent = fmtPct(state.scaleMax, 0);
  }

  const dl = $("dot-legend");
  if (!state.showDots) {
    dl.classList.add("hidden");
  } else if (isPgs) {
    dl.classList.remove("hidden");
    const tr = activePgsTrait();
    const marks = state.pgsScale === "shrunk"
      ? [[-1.5 * tr.r, "Lower"], [0, "Mean"], [1.5 * tr.r, "Higher"]]
      : [[-1.8, "−2 SD"], [0, "0 SD"], [1.8, "+2 SD"]];
    dl.innerHTML = marks
      .map(([v, lbl]) => `<span class="dot-legend-item"><i class="gt-swatch" style="background:${pgsDotColor(v, tr)}"></i>${lbl}</span>`)
      .join("");
  } else {
    dl.classList.remove("hidden");
    const keys = Object.keys(state.snp.gt_counts).sort();
    dl.innerHTML = keys
      .map((g) => `<span class="dot-legend-item"><i class="gt-swatch" style="background:${state.gtColorMap[g]}"></i>${fmtGt(g)}</span>`)
      .join("");
  }
}

function renderPgsCardHtml(tr, zRawVal, opts = {}) {
  const shr = tr.r * zRawVal;
  const pct = ordinalPct(normCDF(shr));
  const loPct = ordinalPct(normCDF(shr - tr.half_iqr_sd));
  const hiPct = ordinalPct(normCDF(shr + tr.half_iqr_sd));
  const toPos = (x) => Math.max(2, Math.min(98, ((x + 1.8) / 3.6) * 100));
  const dotX = toPos(shr);
  const rLo = toPos(shr - tr.half_iqr_sd);
  const rHi = toPos(shr + tr.half_iqr_sd);
  const col = shr >= 0.04 ? "#b83625" : shr <= -0.04 ? "#276296" : "#6c737c";
  const active = opts.active ? " active" : "";
  const probHtml = opts.probs ? renderProbBarHtml(tr, opts.probs) : "";
  return `
    <div class="pgs-card${active}" data-pgs-card="${tr.key}">
      <div class="pgs-card-head">
        <span class="pgs-card-title">${esc(tr.name)}</span>
        <span class="pgs-card-score" style="color:${col}">${fmtSD(shr, 2)} (${pct})</span>
      </div>
      <div class="pgs-card-tags">
        <span class="pgs-pill pgs-pill-cat">${esc(tr.category)}</span>
        <span class="pgs-pill">EUR R² ~${Math.round(tr.eur_r2 * 100)}%</span>
        <span class="pgs-pill">50% range: ${loPct}–${hiPct}</span>
        ${opts.showAncR2 ? `<span class="pgs-pill">G25 R² ${(tr.ancestry_r2 * 100).toFixed(1)}%</span>` : ""}
      </div>
      <div class="pgs-slider-track">
        <div class="pgs-slider-mid"></div>
        <div class="pgs-slider-range" style="left:${rLo.toFixed(1)}%;width:${Math.max(2, rHi - rLo).toFixed(1)}%;background:${col}"></div>
        <div class="pgs-slider-dot" style="left:${dotX.toFixed(1)}%;background:${col}"></div>
      </div>
      ${probHtml}
      <div class="pgs-card-meta">
        ${state.pgsAdj ? "G25-adj" : "Raw"} PGS <strong>${fmtSD(zRawVal, 2)}</strong> (r=${tr.r.toFixed(2)}) · ${tr.matched_snps.toLocaleString()} SNPs · ${esc(tr.source)}
      </div>
    </div>`;
}

function renderGroupedPgsCardsHtml(traits, zFn, optsFn) {
  if (traits.length === state.pgsData.traits.length) {
    return PGS_CAT_ORDER.map((cat) => {
      const grp = traits.filter((t) => t.category === cat);
      if (!grp.length) return "";
      return `<div class="pgs-card-group-hdr">${esc(cat)} (${grp.length})</div>` +
        grp.map((t) => renderPgsCardHtml(t, zFn(t), optsFn(t))).join("");
    }).join("");
  }
  return traits.map((t) => renderPgsCardHtml(t, zFn(t), optsFn(t))).join("");
}

function renderPgsControlsAndKPIs() {
  const tr = activePgsTrait();
  if (!tr) return;
  $("pgs-title").textContent = tr.name;
  $("pgs-r2-pill").textContent = `EUR R² ~${Math.round(tr.eur_r2 * 100)}%`;
  $("pgs-cat-pill").textContent = tr.category;
  $("pgs-source").textContent = tr.source;

  const heroProbs = $("pgs-hero-probs");
  if (tr.probs && state.filtered.length > 0) {
    const mp = meanTraitProbs(tr, state.filtered);
    heroProbs.innerHTML = renderProbBarHtml(tr, mp);
    heroProbs.classList.remove("hidden");
  } else {
    heroProbs.innerHTML = "";
    heroProbs.classList.add("hidden");
  }

  let sum = 0;
  for (const s of state.filtered) sum += pgsVal(tr, s.i);
  const mean = state.filtered.length ? sum / state.filtered.length : 0;
  $("pgs-kpi-n").textContent = `${state.filtered.length} / ${state.meta.n_samples}`;
  $("pgs-kpi-mean").textContent = state.filtered.length ? fmtSD(mean, 2) : "—";
  $("pgs-kpi-anc").textContent = `${(tr.ancestry_r2 * 100).toFixed(1)}%`;
  $("pgs-kpi-snps").textContent = fmtSnpCount(tr.matched_snps);

  const vis = visiblePgsTraits(state.pgsCategory);
  $("pgs-list-heading").textContent =
    state.pgsCategory === "all"
      ? `All Traits (${vis.length})`
      : `${state.pgsCategory} (${vis.length})`;

  const renderBtn = (t) => {
    let ssum = 0;
    for (const s of state.filtered) ssum += pgsVal(t, s.i);
    const m = state.filtered.length ? ssum / state.filtered.length : 0;
    const col = m >= 0.03 ? "#a63a24" : m <= -0.03 ? "#245a8a" : "var(--ink-soft)";
    return `
      <button type="button" class="pgs-trait-btn${t.key === tr.key ? " active" : ""}" data-pgs-key="${t.key}">
        <span class="pgs-t-left">
          <span class="pgs-t-name">${esc(t.name)}</span>
          <span class="pgs-t-sub">EUR R² ~${Math.round(t.eur_r2 * 100)}% · G25 R² ${(t.ancestry_r2 * 100).toFixed(1)}%</span>
        </span>
        <span class="pgs-t-val" style="color:${col}">${fmtSD(m, 2)}</span>
      </button>`;
  };

  const list = $("pgs-trait-list");
  if (state.pgsCategory === "all") {
    list.innerHTML = PGS_CAT_ORDER.map((cat) => {
      const grp = vis.filter((t) => t.category === cat);
      if (!grp.length) return "";
      return `<div class="pgs-list-group-hdr">${esc(cat)} (${grp.length})</div>` + grp.map(renderBtn).join("");
    }).join("");
  } else {
    list.innerHTML = vis.map(renderBtn).join("");
  }
  list.querySelectorAll(".pgs-trait-btn").forEach((b) => {
    b.addEventListener("click", () => selectPgsTrait(b.dataset.pgsKey));
  });
  document.querySelectorAll("#pgs-strip .cat-tab").forEach((ch) => {
    const on = ch.dataset.pgsCat === state.pgsCategory;
    ch.classList.toggle("active", on);
    ch.setAttribute("aria-selected", on ? "true" : "false");
  });
  document.querySelectorAll("#pgs-cat-pills .pgs-cat-pill-btn").forEach((ch) => {
    const on = ch.dataset.pgsCat === state.pgsCategory;
    ch.classList.toggle("active", on);
    ch.setAttribute("aria-selected", on ? "true" : "false");
  });
}

function renderTargetsAndKPIs() {
  const snp = state.snp;
  $("snp-rsid").textContent = snp.rsid;
  $("snp-locus").textContent = `chr${snp.chrom}:${snp.pos.toLocaleString()}`;
  const preset = state.presetMap.get(snp.rsid.toLowerCase());
  $("snp-note").textContent = preset ? `${preset.label} · GRCh37` : `GRCh37 autosome · 100% cohort call rate`;

  // Compute counts on ACTIVE filtered cohort
  const ac = {};
  const gc = {};
  let called = 0;
  let kTot = 0;
  let dTot = 0;
  for (const s of state.filtered) {
    const gt = state.gtStrings[s.i];
    if (!gt || gt === "--") continue;
    called++;
    gc[gt] = (gc[gt] || 0) + 1;
    ac[gt[0]] = (ac[gt[0]] || 0) + 1;
    ac[gt[1]] = (ac[gt[1]] || 0) + 1;
    const st = sampleStat(s.i);
    if (st) { kTot += st[0]; dTot += st[1]; }
  }

  $("kpi-n").textContent = `${called} / ${snp.total}`;
  $("kpi-freq").textContent = dTot ? fmtPct(kTot / dTot, 1) : "—";
  const allAlleles = snp.alleles;
  if (allAlleles.length >= 2 && called > 0) {
    const sortedByFreq = [...allAlleles].sort((a, b) => (ac[a] || 0) - (ac[b] || 0));
    const minor = sortedByFreq[0];
    $("kpi-maf").textContent = `${minor} ${fmtPct((ac[minor] || 0) / (2 * called), 1)}`;
  } else {
    $("kpi-maf").textContent = "Monomorphic";
  }
  $("kpi-hwe").textContent = fmtP(snp.hwe_p);

  const list = $("target-list");
  const sortedAlleles = [...allAlleles].sort((a, b) => (snp.allele_counts[b] || 0) - (snp.allele_counts[a] || 0));
  const sortedGts = Object.keys(snp.gt_counts).sort();
  let items = [];

  if (state.mode === "allele") {
    items = sortedAlleles.map((a) => {
      const k = ac[a] || 0;
      const den = called * 2;
      const color = state.gtColorMap[a + a] || "#a63a24";
      return { key: a, name: a, desc: "nucleotide", pct: den ? k / den : 0, cnt: `${k}/${den}`, color };
    });
  } else if (state.mode === "genotype") {
    items = sortedGts.map((g) => {
      const k = gc[g] || 0;
      const kind = g[0] === g[1] ? "homozygote" : "heterozygote";
      return { key: g, name: fmtGt(g), desc: kind, pct: called ? k / called : 0, cnt: `${k}/${called}`, color: state.gtColorMap[g] };
    });
  } else {
    items = sortedAlleles.map((a) => {
      const k = sortedGts.reduce((acc, g) => acc + (g[0] === a || g[1] === a ? gc[g] || 0 : 0), 0);
      const color = state.gtColorMap[a + a] || "#a63a24";
      return { key: a, name: `${a}+`, desc: `≥1 copy of ${a}`, pct: called ? k / called : 0, cnt: `${k}/${called}`, color };
    });
  }

  if (!items.some((it) => it.key === state.target) && items.length) {
    state.target = items[0].key;
  }

  list.innerHTML = items
    .map(
      (it) => `
      <button type="button" class="target-btn${it.key === state.target ? " active" : ""}" data-target="${it.key}">
        <span class="fill-bg" style="width:${(it.pct * 100).toFixed(1)}%"></span>
        <span class="target-left">
          <i class="gt-swatch" style="background:${it.color}"></i>
          <span>
            <span class="target-name">${it.name}</span>
            <span class="target-desc">${it.desc}</span>
          </span>
        </span>
        <span class="target-right">
          <span class="target-pct">${fmtPct(it.pct, 1)}</span>
          <span class="target-cnt">${it.cnt}</span>
        </span>
      </button>`
    )
    .join("");

  list.querySelectorAll(".target-btn").forEach((btn) => {
    btn.addEventListener("click", () => {
      state.target = btn.dataset.target;
      updateAll();
    });
  });

  // Update active state on SNP preset chips
  document.querySelectorAll("#preset-strip .preset-chip").forEach((ch) => {
    ch.classList.toggle("active", ch.dataset.rsid.toLowerCase() === snp.rsid.toLowerCase());
  });
}

function renderSummaryCharts() {
  const isPgs = state.viewMode === "pgs";
  const maxAbs = isPgs ? Math.max(0.25, Math.abs(state.scaleMax) * 1.45) : 1;
  const toDivPct = (x) => Math.max(0, Math.min(100, ((x + maxAbs) / (2 * maxAbs)) * 100));

  const ciHint = document.querySelector("#tab-summary .section-head .hint");
  if (ciHint) ciHint.textContent = isPgs ? "Mean ± 95% CI" : "Wilson 95% CI";

  // 1. Kars 6 macro-regions
  const rAgg = aggregateBy(state.filtered, (s) => s.reg);
  const regEl = $("chart-regions");
  regEl.innerHTML = KARS_ORDER.map((r) => {
    const b = rAgg.get(r);
    const n = b ? b.n : 0;
    const active = state.regions.has(r) ? " active" : "";
    if (isPgs) {
      const [mean, lo, hi] = bucketMeanCI(b);
      const col = n ? valueToColor(mean) : "#ccc6ba";
      const xm = toDivPct(mean);
      const fLeft = Math.min(50, xm);
      const fWidth = Math.max(1, Math.abs(xm - 50));
      const cLo = toDivPct(lo);
      const cHi = toDivPct(hi);
      return `
        <div class="bar-row${active}" data-reg="${r}" title="Click to toggle TR-${r} filter">
          <div class="bar-meta">
            <span class="bar-label"><span class="code">TR-${r}</span>${KARS_SHORT[r]}</span>
            <span class="bar-val">${n ? fmtSD(mean, 2) : "—"} · n=${n}</span>
          </div>
          <div class="bar-track diverging">
            <div class="bar-zero-line"></div>
            ${n ? `<div class="bar-div-fill" style="left:${fLeft.toFixed(1)}%;width:${fWidth.toFixed(1)}%;background:${col}"></div>` : ""}
            ${n > 1 ? `<div class="bar-ci" style="left:${cLo.toFixed(1)}%;width:${Math.max(1, cHi - cLo).toFixed(1)}%"></div>` : ""}
          </div>
        </div>`;
    }
    const [p, lo, hi] = b ? wilsonCI(b.k, b.denom) : [0, 0, 0];
    const col = n ? valueToColor(p) : "#ccc6ba";
    return `
      <div class="bar-row${active}" data-reg="${r}" title="Click to toggle TR-${r} filter">
        <div class="bar-meta">
          <span class="bar-label"><span class="code">TR-${r}</span>${KARS_SHORT[r]}</span>
          <span class="bar-val">${n ? fmtPct(p, 1) : "—"} · n=${n}</span>
        </div>
        <div class="bar-track">
          <div class="bar-fill" style="width:${(p * 100).toFixed(1)}%;background:${col}"></div>
          ${n ? `<div class="bar-ci" style="left:${(lo * 100).toFixed(1)}%;width:${((hi - lo) * 100).toFixed(1)}%"></div>` : ""}
        </div>
      </div>`;
  }).join("");
  regEl.querySelectorAll(".bar-row").forEach((row) => {
    row.addEventListener("click", () => toggleRegionFilter(row.dataset.reg));
  });

  // 2. Geographic & East Eurasian correlations
  const lons = [], lats = [], ees = [], yGeo = [], yEe = [];
  for (const s of state.filtered) {
    const st = sampleStat(s.i);
    if (!st) continue;
    const val = st[0];
    const [lat, lon] = getCoords(s);
    lons.push(lon);
    lats.push(lat);
    yGeo.push(val);
    if (s.ee !== null && s.ee !== undefined) {
      ees.push(s.ee);
      yEe.push(val);
    }
  }
  const clines = [
    ["West → East", pearsonR(lons, yGeo)],
    ["South → North", pearsonR(lats, yGeo)],
    ["E. Eurasian %", pearsonR(ees, yEe)],
  ];
  $("cline-grid").innerHTML = clines
    .map(([name, res]) => {
      const rTxt = Number.isNaN(res.r) ? "—" : `${res.r >= 0 ? "+" : ""}${res.r.toFixed(3)}`;
      const sig = !Number.isNaN(res.p) && res.p < 0.05;
      return `
        <div class="cline-card">
          <span class="cline-name">${name}</span>
          <strong class="cline-r" style="color:${sig ? "var(--accent-ink)" : "var(--ink)"}">${rTxt}</strong>
          <span class="cline-p">p=${fmtP(res.p)}</span>
        </div>`;
    })
    .join("");

  // 3. Genetic groups breakdown
  const gAgg = aggregateBy(state.filtered, (s) => s.gkey);
  const rows = state.meta.groups
    .map((g) => {
      const b = gAgg.get(g.key);
      if (!b || b.n === 0) return null;
      if (isPgs) {
        const [mean, lo, hi] = bucketMeanCI(b);
        return { key: g.key, label: g.label, n: b.n, val: mean, lo, hi };
      }
      const [p, lo, hi] = wilsonCI(b.k, b.denom);
      return { key: g.key, label: g.label, n: b.n, val: p, lo, hi };
    })
    .filter(Boolean);
  rows.sort(state.groupSortByFreq ? (a, b) => b.val - a.val || b.n - a.n : (a, b) => b.n - a.n);
  $("btn-sort-groups").textContent = state.groupSortByFreq ? "Sort by n" : (isPgs ? "Sort by SD" : "Sort by freq");
  const grpEl = $("chart-groups");
  grpEl.innerHTML = rows
    .map((r) => {
      if (isPgs) {
        const xm = toDivPct(r.val);
        const fLeft = Math.min(50, xm);
        const fWidth = Math.max(1, Math.abs(xm - 50));
        const cLo = toDivPct(r.lo);
        const cHi = toDivPct(r.hi);
        return `
          <div class="bar-row${state.group === r.key ? " active" : ""}" data-gkey="${r.key}" title="Click to filter to ${esc(r.label)}">
            <div class="bar-meta">
              <span class="bar-label">${esc(r.label)}</span>
              <span class="bar-val">${fmtSD(r.val, 2)} · ${r.n}</span>
            </div>
            <div class="bar-track diverging">
              <div class="bar-zero-line"></div>
              <div class="bar-div-fill" style="left:${fLeft.toFixed(1)}%;width:${fWidth.toFixed(1)}%;background:${valueToColor(r.val)}"></div>
              ${r.n > 1 ? `<div class="bar-ci" style="left:${cLo.toFixed(1)}%;width:${Math.max(1, cHi - cLo).toFixed(1)}%"></div>` : ""}
            </div>
          </div>`;
      }
      return `
        <div class="bar-row${state.group === r.key ? " active" : ""}" data-gkey="${r.key}" title="Click to filter to ${esc(r.label)}">
          <div class="bar-meta">
            <span class="bar-label">${esc(r.label)}</span>
            <span class="bar-val">${fmtPct(r.val, 1)} · ${r.n}</span>
          </div>
          <div class="bar-track">
            <div class="bar-fill" style="width:${(r.val * 100).toFixed(1)}%;background:${valueToColor(r.val)}"></div>
            <div class="bar-ci" style="left:${(r.lo * 100).toFixed(1)}%;width:${((r.hi - r.lo) * 100).toFixed(1)}%"></div>
          </div>
        </div>`;
    })
    .join("");
  grpEl.querySelectorAll(".bar-row").forEach((row) => {
    row.addEventListener("click", () => {
      state.group = state.group === row.dataset.gkey ? "all" : row.dataset.gkey;
      $("group-select").value = state.group;
      updateAll();
    });
  });

  // 4. Categorized PGS overview cards (in PGS mode) OR HWE table (in SNP mode)
  const hweSec = $("hwe-section");
  const pgsOv = $("pgs-overview-section");
  if (isPgs && state.pgsData) {
    hweSec.classList.add("hidden");
    pgsOv.classList.remove("hidden");
    const vis = visiblePgsTraits(state.pgsCategory);
    $("pgs-overview-heading").textContent =
      state.pgsCategory === "all"
        ? `Active Cohort · All ${vis.length} Traits`
        : `Active Cohort · ${state.pgsCategory} (${vis.length})`;
    $("pgs-overview-tag").textContent = `n=${state.filtered.length} · ${state.pgsAdj ? "G25-adj" : "raw"}`;
    const box = $("pgs-overview-cards");
    box.innerHTML = renderGroupedPgsCardsHtml(
      vis,
      (tr) => {
        let sumZ = 0;
        for (const s of state.filtered) sumZ += pgsRawZ(tr, s.i);
        return state.filtered.length ? sumZ / state.filtered.length : 0;
      },
      (tr) => ({
        active: tr.key === state.pgsKey,
        showAncR2: true,
        probs: tr.probs ? meanTraitProbs(tr, state.filtered) : null,
      })
    );
    box.querySelectorAll("[data-pgs-card]").forEach((card) => {
      card.addEventListener("click", () => selectPgsTrait(card.dataset.pgsCard));
    });
  } else {
    pgsOv.classList.add("hidden");
    const alleles = [...state.snp.alleles].sort();
    if (alleles.length === 2 && state.filtered.length > 0) {
      hweSec.classList.remove("hidden");
      const [a1, a2] = alleles;
      const gc = { [a1 + a1]: 0, [a1 + a2]: 0, [a2 + a2]: 0 };
      let n = 0;
      for (const s of state.filtered) {
        const g = state.gtStrings[s.i];
        if (g in gc) { gc[g]++; n++; }
      }
      const p1 = n ? (2 * gc[a1 + a1] + gc[a1 + a2]) / (2 * n) : 0;
      const p2 = 1 - p1;
      const exp = { [a1 + a1]: n * p1 * p1, [a1 + a2]: n * 2 * p1 * p2, [a2 + a2]: n * p2 * p2 };
      $("hwe-badge").textContent = `Full cohort exact p = ${fmtP(state.snp.hwe_p)}`;
      $("hwe-table").innerHTML =
        `<span class="hwe-hdr">Genotype</span><span class="hwe-hdr">Obs</span><span class="hwe-hdr">Exp</span><span class="hwe-hdr">Obs %</span>` +
        [a1 + a1, a1 + a2, a2 + a2]
          .map(
            (g) => `
            <span><i class="gt-swatch" style="display:inline-block;margin-right:5px;background:${state.gtColorMap[g]}"></i><strong style="font-family:var(--font-mono)">${fmtGt(g)}</strong></span>
            <span>${gc[g]}</span>
            <span style="color:var(--muted)">${exp[g].toFixed(1)}</span>
            <span>${n ? fmtPct(gc[g] / n, 1) : "—"}</span>`
          )
          .join("");
    } else {
      hweSec.classList.add("hidden");
    }
  }
}

function selectSample(id, switchTab = false) {
  state.selectedId = id;
  if (switchTab) activateTab("sample");
  const s = state.samples.find((x) => x.id === id);
  renderSampleDetail(s || null);
  renderMapSVG();
  renderTable();
}

function renderSampleDetail(s) {
  const el = $("sample-detail");
  if (!s) {
    el.innerHTML = `<div class="empty-state">Click any sample dot on the map or pick a row in the Table tab to inspect its polygenic profile, Moriopoulos G25 distances, 2-way oracles, haplogroups, and Dodecad-K12b breakdown.</div>`;
    return;
  }
  const gt = state.gtStrings[s.i];
  const color = state.gtColorMap[gt] || "#555";
  const trActive = state.viewMode === "pgs" ? activePgsTrait() : null;
  const headBadge =
    state.viewMode === "pgs" && trActive
      ? (() => {
          const z0 = pgsRawZ(trActive, s.i);
          const v0 = pgsVal(trActive, s.i);
          const tc = Math.abs(z0) < 0.85 ? "#192129" : "#fff";
          return `<span class="sd-gt-badge" style="background:${pgsDotColor(v0, trActive)};color:${tc};border:1px solid rgba(25,33,41,0.14);font-size:12px" title="${esc(trActive.name)}">${fmtSD(v0, 2)}</span>`;
        })()
      : `<span class="sd-gt-badge" style="background:${color}" title="${state.snp ? state.snp.rsid : ""} genotype">${fmtGt(gt || "--")}</span>`;
  const pgsProfileHtml = state.pgsData
    ? (() => {
        const sampleCat = state.pgsSampleCat || "all";
        const sTraits = visiblePgsTraits(sampleCat);
        const catBtns = [
          { key: "all", label: `All (${state.pgsData.traits.length})` },
          ...PGS_CAT_ORDER.map((c) => ({
            key: c,
            label: `${PGS_CAT_SHORT[c]} (${state.pgsData.traits.filter((t) => t.category === c).length})`,
          })),
        ]
          .map(
            (b) =>
              `<button type="button" class="pgs-cat-pill-btn${sampleCat === b.key ? " active" : ""}" data-sample-cat="${esc(b.key)}">${esc(b.label)}</button>`
          )
          .join("");
        return `<div class="sd-block">
          <h4>Polygenic Profile (${state.pgsAdj ? "G25-Adjusted" : "Raw Within-Cohort"})</h4>
          <div class="pgs-sample-cat-bar">${catBtns}</div>
          <div class="pgs-cards-stack">${renderGroupedPgsCardsHtml(
            sTraits,
            (t) => pgsRawZ(t, s.i),
            (t) => ({
              active: state.viewMode === "pgs" && t.key === state.pgsKey,
              probs: t.probs ? t.probs.values[s.i] : null,
            })
          )}</div>
        </div>`;
      })()
    : "";
  const isConc = KARS_ORDER.includes(s.creg);
  const confLabel = s.conf === "high" ? "High confidence" : s.conf === "medium" ? "Medium confidence" : "Low / Mixed / Anchor";
  const dodeNames = state.meta.dodecad_components;

  let dodeHtml = `<p class="method-note">No Dodecad-K12b record in the Casper sample sheet.</p>`;
  if (s.dode && s.dode.some((v) => v !== null)) {
    dodeHtml = `
      <div class="dode-bar">${s.dode
        .map((v, idx) => (v && v > 0 ? `<span title="${dodeNames[idx]}: ${v}%" style="width:${v}%;background:${DODE_COLORS[idx]}"></span>` : ""))
        .join("")}</div>
      <div class="dode-grid tabular">${s.dode
        .map((v, idx) => (v && v > 0 ? `<div class="dode-item"><span><i class="dode-dot" style="background:${DODE_COLORS[idx]}"></i>${dodeNames[idx].replace("_", " ")}</span><strong>${v.toFixed(1)}%</strong></div>` : ""))
        .join("")}</div>
      ${s.ee !== null ? `<p class="method-note" style="margin-top:6px">Total East Eurasian (Siberian + E/SE Asian): <strong>${s.ee.toFixed(2)}%</strong></p>` : ""}`;
  }

  el.innerHTML = `
    <div class="sd-head">
      <div>
        <h3 class="sd-id">${esc(s.id)}</h3>
        <div class="sd-sub">${esc(s.lab || "—")}${s.pid ? " · " + esc(s.pid) : ""}${s.ged ? " · " + esc(s.ged) : ""}</div>
      </div>
      ${headBadge}
    </div>
    <div class="badge-row">
      <span class="tag">${esc(s.grp)}</span>
      <span class="tag conf-${s.conf}">${isConc ? (s.reg === s.creg ? `Conclusive TR-${s.creg}` : `PaperID TR-${s.creg} → Genetic TR-${s.reg}`) : `Inferred TR-${s.reg}`} · ${confLabel}</span>
      ${s.lang ? `<span class="tag">${esc(s.lang)}</span>` : ""}
      ${s.unc ? `<span class="tag conf-low">Uncertain LP↔SRS sheet match</span>` : ""}
      ${s.rel ? `<span class="tag conf-low">1st-degree relative</span>` : ""}
    </div>
    <div class="kv-grid">
      <div class="kv"><span>Placed Province</span><strong>${esc(s.prov_name)} (${esc(s.nuts)})</strong></div>
      <div class="kv"><span>Coords (TR / Anc.)</span><strong class="tabular">${s.lat.toFixed(2)}, ${s.lon.toFixed(2)}<br/><span style="font-weight:400;color:var(--muted)">${s.alat.toFixed(2)}, ${s.alon.toFixed(2)}</span></strong></div>
      <div class="kv"><span>Sex</span><strong>${esc(s.sex || "—")}</strong></div>
      <div class="kv"><span>mtDNA (MTree)</span><strong>${esc(s.mt || "—")}</strong></div>
      <div class="kv"><span>Y-DNA HG</span><strong>${esc(s.ydna || "—")}</strong></div>
      <div class="kv"><span>YFull Terminal</span><strong>${esc(s.yfull || "—")}</strong></div>
    </div>
    <p class="method-note">Placement: ${esc(s.method)}</p>

    ${pgsProfileHtml}

    <div class="sd-block">
      <h4>Closest Moriopoulos 2026 G25 Distances</h4>
      <div class="dist-list">${s.dists
        .map(([name, n, d]) => {
          const cls = d < 0.02 ? "" : d < 0.03 ? " mid" : " far";
          return `<div class="dist-row"><span class="dist-num${cls}">${d.toFixed(4)}</span><span class="dist-name" title="${esc(name)} (n=${n})">${esc(name)} <span style="color:var(--muted)">(n=${n})</span></span></div>`;
        })
        .join("")}</div>
    </div>

    <div class="sd-block">
      <h4>Top 2-Way Moriopoulos G25 Oracles</h4>
      <div>${s.oracles
        .map(
          ([a, wa, b, wb, d]) =>
            `<div class="oracle-row"><span><strong>${wa.toFixed(1)}%</strong> ${esc(a)} + <strong>${wb.toFixed(1)}%</strong> ${esc(b)}</span><span class="mono-pill tabular">${d.toFixed(4)}</span></div>`
        )
        .join("")}</div>
    </div>

    ${s.notes && s.notes.length ? `<div class="sd-block"><h4>Casper Sheet — Dodecad-K12b Oracle &amp; IBD Notes</h4>${s.notes.map((n) => {
      const isOracle = n.includes("@");
      const lbl = isOracle ? "K12b Oracle" : "IBD / Note";
      return `<div class="sheet-note-item"><strong style="color:var(--muted);font-weight:600">${lbl}:</strong> ${esc(n)}</div>`;
    }).join("")}${s.notes.some((n) => n.includes("@")) ? `<p class="method-note" style="margin-top:4px"><code>@</code> values are 12-component Dodecad-K12b calculator distances, not documented birthplaces.</p>` : ""}</div>` : ""}

    <div class="sd-block">
      <h4>Dodecad-K12b Admixture</h4>
      ${dodeHtml}
    </div>

    <button id="btn-copy-g25" class="copy-g25-btn" type="button">Copy Scaled G25 Coordinate</button>`;

  $("btn-copy-g25").addEventListener("click", async (ev) => {
    const btn = ev.currentTarget;
    try {
      await navigator.clipboard.writeText(s.g25);
      btn.textContent = "Copied G25 to clipboard";
    } catch {
      btn.textContent = "Clipboard unavailable (see G25_coordinates.txt)";
    }
    setTimeout(() => { btn.textContent = "Copy Scaled G25 Coordinate"; }, 1800);
  });
  el.querySelectorAll("[data-sample-cat]").forEach((btn) => {
    btn.addEventListener("click", () => {
      state.pgsSampleCat = btn.dataset.sampleCat;
      renderSampleDetail(s);
    });
  });
  el.querySelectorAll("[data-pgs-card]").forEach((card) => {
    card.addEventListener("click", () => {
      const tr = state.pgsMap.get(card.dataset.pgsCard);
      if (tr && state.pgsCategory !== "all" && tr.category !== state.pgsCategory) {
        state.pgsCategory = tr.category;
      }
      state.pgsKey = card.dataset.pgsCard;
      setViewMode("pgs");
    });
  });
}

function renderTable() {
  const isPgs = state.viewMode === "pgs";
  const trActive = isPgs ? activePgsTrait() : null;
  if ($("th-gt")) $("th-gt").textContent = isPgs && trActive ? trActive.short : "GT";
  const q = $("table-filter").value.trim().toLowerCase();
  const sortKey = $("table-sort").value;
  let rows = state.filtered;
  if (q) {
    rows = rows.filter(
      (s) =>
        s.id.toLowerCase().includes(q) ||
        (s.lab && s.lab.toLowerCase().includes(q)) ||
        (s.pid && s.pid.toLowerCase().includes(q)) ||
        s.prov_name.toLowerCase().includes(q) ||
        s.grp.toLowerCase().includes(q) ||
        s.d1[0].toLowerCase().includes(q)
    );
  }
  rows = [...rows].sort((a, b) => {
    if (sortKey === "gt") {
      if (isPgs && trActive) return pgsVal(trActive, b.i) - pgsVal(trActive, a.i);
      return state.gtStrings[a.i].localeCompare(state.gtStrings[b.i]);
    }
    if (sortKey === "reg") return a.reg.localeCompare(b.reg) || a.prov_name.localeCompare(b.prov_name);
    if (sortKey === "prov") return a.prov_name.localeCompare(b.prov_name);
    if (sortKey === "dist") return a.d1[2] - b.d1[2];
    if (sortKey === "ee") return (b.ee ?? -1) - (a.ee ?? -1);
    return a.id.localeCompare(b.id);
  });
  $("table-meta").textContent = `Showing ${rows.length} of ${state.filtered.length} active samples`;
  const tb = $("sample-tbody");
  tb.innerHTML = rows
    .map((s) => {
      const sel = s.id === state.selectedId ? " class=\"selected\"" : "";
      let valCell = "";
      if (isPgs && trActive) {
        const v = pgsVal(trActive, s.i);
        const c = v >= 0.05 ? "#a63a24" : v <= -0.05 ? "#245a8a" : "var(--ink-soft)";
        valCell = `<td class="gt-cell" style="color:${c}">${v >= 0 ? "+" : ""}${v.toFixed(2)}</td>`;
      } else {
        const gt = state.gtStrings[s.i];
        valCell = `<td class="gt-cell" style="color:${state.gtColorMap[gt]}">${fmtGt(gt)}</td>`;
      }
      return `<tr${sel} data-sid="${s.id}">
        <td style="font-family:var(--font-mono)" title="${esc(s.id)}">${esc(s.id.replace("LP6008", "LP…"))}</td>
        ${valCell}
        <td>${KARS_ORDER.includes(s.creg) ? `<strong>${s.reg}</strong>` : s.reg}</td>
        <td title="${esc(s.prov_name)}">${esc(s.prov_name)}</td>
        <td title="${esc(s.d1[0])} (${s.d1[2].toFixed(4)})">${esc(s.d1[0])}</td>
      </tr>`;
    })
    .join("");
  tb.querySelectorAll("tr").forEach((tr) => {
    tr.addEventListener("click", () => selectSample(tr.dataset.sid, true));
  });
}

function toggleRegionFilter(r) {
  if (state.regions.has(r)) state.regions.delete(r);
  else state.regions.add(r);
  document.querySelectorAll(".reg-chip").forEach((ch) => {
    ch.classList.toggle("active", state.regions.has(ch.dataset.reg));
  });
  updateAll();
}

function activateTab(name) {
  document.querySelectorAll(".tab-btn").forEach((b) => {
    const on = b.dataset.tab === name;
    b.classList.toggle("active", on);
    b.setAttribute("aria-selected", on ? "true" : "false");
  });
  document.querySelectorAll(".tab-pane").forEach((p) => {
    p.classList.toggle("active", p.id === `tab-${name}`);
  });
}

function setViewMode(mode) {
  if (mode === "pgs" && !state.pgsData) return;
  state.viewMode = mode;
  const isPgs = mode === "pgs";
  document.querySelectorAll("[data-view]").forEach((b) => {
    const on = b.dataset.view === mode;
    b.classList.toggle("active", on);
    b.setAttribute("aria-selected", on ? "true" : "false");
  });
  $("snp-search-wrap").classList.toggle("hidden", isPgs);
  $("preset-strip").classList.toggle("hidden", isPgs);
  $("pgs-strip").classList.toggle("hidden", !isPgs);
  $("snp-hero-section").classList.toggle("hidden", isPgs);
  $("snp-metric-section").classList.toggle("hidden", isPgs);
  $("pgs-hero-section").classList.toggle("hidden", !isPgs);
  $("pgs-control-section").classList.toggle("hidden", !isPgs);
  $("btn-palette").textContent = activePalette().name;
  $("btn-scale-mode").textContent = state.autoScale ? "Auto scale" : (isPgs ? "Fixed SD" : "0–100%");
  const url = new URL(window.location.href);
  if (isPgs) {
    url.searchParams.set("view", "pgs");
    url.searchParams.set("pgs", state.pgsKey);
  } else {
    url.searchParams.delete("view");
    url.searchParams.delete("pgs");
  }
  window.history.replaceState(null, "", url.toString());
  updateAll();
}

function selectPgsCategory(cat) {
  if (!state.pgsData) return;
  state.pgsCategory = cat || "all";
  state.pgsSampleCat = state.pgsCategory;
  const vis = visiblePgsTraits(state.pgsCategory);
  if (vis.length && !vis.some((t) => t.key === state.pgsKey)) {
    state.pgsKey = vis[0].key;
  }
  const url = new URL(window.location.href);
  if (state.viewMode === "pgs") {
    url.searchParams.set("pgs", state.pgsKey);
    if (state.pgsCategory === "all") url.searchParams.delete("cat");
    else url.searchParams.set("cat", state.pgsCategory);
    window.history.replaceState(null, "", url.toString());
  }
  updateAll();
}

function selectPgsTrait(key) {
  const tr = state.pgsMap.get(key);
  if (!tr) return;
  state.pgsKey = key;
  if (state.pgsCategory !== "all" && tr.category !== state.pgsCategory) {
    state.pgsCategory = tr.category;
    state.pgsSampleCat = tr.category;
  }
  const url = new URL(window.location.href);
  if (state.viewMode === "pgs") {
    url.searchParams.set("pgs", key);
    window.history.replaceState(null, "", url.toString());
  }
  updateAll();
}

function updateAll() {
  if (state.viewMode === "snp" && !state.snp) return;
  if (state.viewMode === "pgs" && !activePgsTrait()) return;
  applyFilters();
  if (state.viewMode === "pgs") renderPgsControlsAndKPIs();
  else renderTargetsAndKPIs();
  renderMapSVG();
  renderSummaryCharts();
  renderTable();
  if (state.selectedId) {
    renderSampleDetail(state.samples.find((s) => s.id === state.selectedId) || null);
  }
}

async function loadSnp(query, preferredTarget = null) {
  const q = query.trim();
  if (!q) return;
  $("search-error").classList.add("hidden");
  $("search-dropdown").classList.add("hidden");
  try {
    const data = await staticStore.lookup(q);
    if (data.error) {
      const box = $("search-error");
      const sugs = (data.suggestions || [])
        .map((s) => `<button type="button" data-q="${esc(s.rsid)}">${esc(s.rsid)} (${s.chrom}:${s.pos.toLocaleString()})</button>`)
        .join("");
      box.innerHTML = `<div>${esc(data.error || "SNP not found.")}</div>${sugs ? `<div style="margin-top:3px">Nearby / similar: ${sugs}</div>` : ""}`;
      box.classList.remove("hidden");
      box.querySelectorAll("button").forEach((b) => {
        b.addEventListener("click", () => loadSnp(b.dataset.q));
      });
      return;
    }
    state.snp = data;
    state.gtCodes = data._codes;
    state.gtStrings = data._strs;
    state.gtColorMap = buildGtColorMap(data.alleles, Object.keys(data.gt_counts).sort());
    $("snp-input").value = data.rsid;

    const preset = state.presetMap.get(data.rsid.toLowerCase());
    if (preferredTarget) {
      state.target = preferredTarget;
    } else if (state.mode === "allele" || state.mode === "carrier") {
      state.target = preset && data.alleles.includes(preset.allele) ? preset.allele : data.alleles[0];
    } else {
      const gts = Object.keys(data.gt_counts).sort();
      const prefA = preset ? preset.allele : data.alleles[0];
      state.target = gts.includes(prefA + prefA) ? prefA + prefA : gts[0];
    }
    const url = new URL(window.location.href);
    url.searchParams.set("snp", data.rsid);
    window.history.replaceState(null, "", url.toString());
    updateAll();
  } catch (err) {
    const box = $("search-error");
    box.textContent = `Request failed: ${err.message}`;
    box.classList.remove("hidden");
  }
}

function exportCSV() {
  const cell = (v) => {
    const s = v === null || v === undefined ? "" : String(v);
    return /[",\n]/.test(s) ? `"${s.replace(/"/g, '""')}"` : s;
  };
  if (state.viewMode === "pgs" && state.pgsData) {
    const traits = state.pgsData.traits;
    const eyeTr = state.pgsMap.get("EYE");
    const cols = [
      "sample_id", "lab_id", "paper_id", "conclusive_region", "assigned_region",
      "nuts_region", "province", "lat", "lon", "confidence", "group", "sex", "east_eurasian_pct",
      ...traits.flatMap((t) => [`${t.key}_z_raw`, `${t.key}_z_g25adj`]),
      ...(eyeTr && eyeTr.probs ? ["EYE_p_brown", "EYE_p_interm", "EYE_p_blue"] : []),
    ];
    const lines = [cols.join(",")];
    for (const s of state.filtered) {
      lines.push(
        [
          s.id, s.lab, s.pid, s.creg, s.reg, s.nuts, s.prov_name, s.lat, s.lon,
          s.conf, s.grp, s.sex, s.ee,
          ...traits.flatMap((t) => [t.z_raw[s.i], t.z_adj[s.i]]),
          ...(eyeTr && eyeTr.probs ? eyeTr.probs.values[s.i] : []),
        ].map(cell).join(",")
      );
    }
    const blob = new Blob([lines.join("\n") + "\n"], { type: "text/csv;charset=utf-8" });
    const a = document.createElement("a");
    a.href = URL.createObjectURL(blob);
    a.download = `kars2021_polygenic_${traits.length}traits_n${state.filtered.length}.csv`;
    a.click();
    URL.revokeObjectURL(a.href);
    return;
  }
  if (!state.snp) return;
  const cols = [
    "rsid", "chrom", "pos", "genotype", "metric", "metric_num", "metric_den",
    "sample_id", "lab_id", "paper_id", "conclusive_region", "assigned_region",
    "nuts_region", "province", "lat", "lon", "ancestral_lat", "ancestral_lon",
    "confidence", "group", "sex", "ydna", "yfull", "mtdna", "east_eurasian_pct",
    "top_moriopoulos_ref", "top_moriopoulos_dist", "best_2way_oracle",
  ];
  const lines = [cols.join(",")];
  const mLabel = metricLabel();
  for (const s of state.filtered) {
    const st = sampleStat(s.i) || ["", ""];
    const o = s.oracles[0];
    const oStr = o ? `${o[1]}% ${o[0]} + ${o[3]}% ${o[2]} (${o[4]})` : "";
    lines.push(
      [
        state.snp.rsid, state.snp.chrom, state.snp.pos, fmtGt(state.gtStrings[s.i]),
        mLabel, st[0], st[1], s.id, s.lab, s.pid, s.creg, s.reg, s.nuts, s.prov_name,
        s.lat, s.lon, s.alat, s.alon, s.conf, s.grp, s.sex, s.ydna, s.yfull, s.mt,
        s.ee, s.d1[0], s.d1[2], oStr,
      ].map(cell).join(",")
    );
  }
  const blob = new Blob([lines.join("\n") + "\n"], { type: "text/csv;charset=utf-8" });
  const a = document.createElement("a");
  a.href = URL.createObjectURL(blob);
  a.download = `${state.snp.rsid}_${state.mode}_${state.target}_n${state.filtered.length}.csv`;
  a.click();
  URL.revokeObjectURL(a.href);
}

function exportPNG() {
  const { width, height } = state.view;
  const dpr = 2;
  const out = document.createElement("canvas");
  out.width = Math.round(width * dpr);
  out.height = Math.round(height * dpr);
  const ctx = out.getContext("2d");
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  ctx.fillStyle = "#dce6ef";
  ctx.fillRect(0, 0, width, height);

  // Draw neighbors under surface
  ctx.fillStyle = "#e9e5dc";
  ctx.strokeStyle = "#cbc5b7";
  ctx.lineWidth = 0.7;
  for (const f of state.neighborsGeo.features) {
    if (f.properties.name === "Turkey") continue;
    ctx.beginPath();
    traceGeomCanvas(ctx, f.geometry);
    ctx.fill();
    ctx.stroke();
  }

  // Surface if active
  if (state.layer === "surface") {
    renderSurfaceCanvas(out, true, dpr);
  }

  // Serialize SVG overlay on top
  const svgClone = $("map-svg").cloneNode(true);
  svgClone.setAttribute("xmlns", "http://www.w3.org/2000/svg");
  // Embed essential inline colors on neighbor polys transparent since already drawn
  svgClone.querySelectorAll(".neighbor-poly").forEach((n) => {
    n.setAttribute("fill", "none");
    n.setAttribute("stroke", "#cbc5b7");
    n.setAttribute("stroke-width", "0.7");
  });
  svgClone.querySelectorAll(".tr-outline-border").forEach((n) => {
    n.setAttribute("fill", "none");
    n.setAttribute("stroke", "rgba(25,33,41,0.58)");
    n.setAttribute("stroke-width", "1.15");
  });
  svgClone.querySelectorAll(".region-badge rect").forEach((r) => {
    r.setAttribute("fill", "rgba(253,252,250,0.9)");
    r.setAttribute("stroke", "rgba(25,33,41,0.28)");
    r.setAttribute("rx", "5");
  });
  svgClone.querySelectorAll(".region-badge text.rb-name").forEach((t) => {
    t.setAttribute("font-family", "sans-serif");
    t.setAttribute("font-size", "10");
    t.setAttribute("font-weight", "700");
    t.setAttribute("fill", "#192129");
    t.setAttribute("text-anchor", "middle");
  });
  svgClone.querySelectorAll(".region-badge text.rb-val").forEach((t) => {
    t.setAttribute("font-family", "monospace");
    t.setAttribute("font-size", "10.5");
    t.setAttribute("font-weight", "700");
    t.setAttribute("fill", "#7d2514");
    t.setAttribute("text-anchor", "middle");
  });
  svgClone.querySelectorAll(".prov-label").forEach((t) => {
    t.setAttribute("font-family", "sans-serif");
    t.setAttribute("font-size", "8");
    t.setAttribute("fill", "#192129");
    t.setAttribute("text-anchor", "middle");
  });
  svgClone.querySelectorAll(".neighbor-label").forEach((t) => {
    t.setAttribute("font-family", "sans-serif");
    t.setAttribute("fill", "rgba(82,88,94,0.58)");
    t.setAttribute("text-anchor", "middle");
  });

  const svgStr = new XMLSerializer().serializeToString(svgClone);
  const blob = new Blob([svgStr], { type: "image/svg+xml;charset=utf-8" });
  const url = URL.createObjectURL(blob);
  const img = new Image();
  img.onload = () => {
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.drawImage(img, 0, 0, width, height);
    URL.revokeObjectURL(url);

    // Draw title card
    const title = $("banner-metric").textContent;
    const sub = $("banner-scope").textContent;
    ctx.fillStyle = "rgba(253,252,250,0.94)";
    ctx.strokeStyle = "#dcd6c9";
    ctx.lineWidth = 1;
    roundRect(ctx, 14, 12, Math.min(width - 28, Math.max(270, sub.length * 6.4 + 28)), 46, 8);
    ctx.fill();
    ctx.stroke();
    ctx.fillStyle = "#192129";
    ctx.font = "bold 15px Georgia, serif";
    ctx.fillText(title, 26, 32);
    ctx.fillStyle = "#66717d";
    ctx.font = "11px sans-serif";
    ctx.fillText(sub, 26, 48);

    // Draw legend card
    const lx = 14, ly = height - 68, lw = 228, lh = 54;
    ctx.fillStyle = "rgba(253,252,250,0.94)";
    roundRect(ctx, lx, ly, lw, lh, 8);
    ctx.fill();
    ctx.stroke();
    ctx.fillStyle = "#192129";
    ctx.font = "bold 11px sans-serif";
    ctx.fillText(metricLabel(), lx + 11, ly + 17);
    const grad = ctx.createLinearGradient(lx + 11, 0, lx + lw - 11, 0);
    for (const [t, [r, g, b]] of activePalette().stops) grad.addColorStop(t, `rgb(${r},${g},${b})`);
    ctx.fillStyle = grad;
    roundRect(ctx, lx + 11, ly + 23, lw - 22, 11, 5);
    ctx.fill();
    ctx.fillStyle = "#434e5a";
    ctx.font = "10px monospace";
    const isPgs = state.viewMode === "pgs";
    ctx.fillText(isPgs ? fmtSD(state.scaleMin, 2) : fmtPct(state.scaleMin, 0), lx + 11, ly + 46);
    ctx.textAlign = "center";
    ctx.fillText(isPgs ? "0.00 SD" : fmtPct((state.scaleMin + state.scaleMax) / 2, 0), lx + lw / 2, ly + 46);
    ctx.textAlign = "right";
    ctx.fillText(isPgs ? fmtSD(state.scaleMax, 2) : fmtPct(state.scaleMax, 0), lx + lw - 11, ly + 46);

    const a = document.createElement("a");
    a.href = out.toDataURL("image/png");
    a.download = isPgs
      ? `PGS_${state.pgsKey}_${state.pgsScale}${state.pgsAdj ? "_G25adj" : ""}_${state.layer}.png`
      : `${state.snp.rsid}_${state.mode}_${state.target}_${state.layer}.png`;
    a.click();
  };
  img.src = url;
}

function roundRect(ctx, x, y, w, h, r) {
  ctx.beginPath();
  ctx.moveTo(x + r, y);
  ctx.arcTo(x + w, y, x + w, y + h, r);
  ctx.arcTo(x + w, y + h, x, y + h, r);
  ctx.arcTo(x, y + h, x, y, r);
  ctx.arcTo(x, y, x + w, y, r);
  ctx.closePath();
}

function esc(str) {
  return String(str ?? "")
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;");
}

function renderMethodology() {
  const m = state.meta;
  const cv = m.validation;
  const rows = KARS_ORDER.map((r) => {
    const st = cv.by_region[r];
    const ep = st.n ? ((100 * st.exact) / st.n).toFixed(1) : "0.0";
    const ap = st.n ? ((100 * st.adjacent) / st.n).toFixed(1) : "0.0";
    return `<tr><td><strong>TR-${r}</strong> · ${KARS_NAMES[r]}</td><td>${st.n}</td><td>${st.exact} (${ep}%)</td><td>${st.adjacent} (${ap}%)</td></tr>`;
  }).join("");

  $("methodology-body").innerHTML = `
    <h3>1. Genotype &amp; Reference Datasets</h3>
    <ul>
      <li><strong>Genotypes:</strong> ${m.n_samples} WGS-derived samples from Kars et al. 2021 (<em>PNAS</em>) in 23andMe raw format (${m.n_snps.toLocaleString()} autosomal SNPs, GRCh37 chr 1–22), losslessly packed into raw-deflate 128-SNP static binary shards (<code>gt_0.bin</code>–<code>gt_4.bin</code>, ~88 MB total; fetched on demand in ~7–14 KB HTTP <code>Range</code> requests and decoded locally in the browser via <code>DecompressionStream</code>). Heterozygous calls are canonicalized alphabetically (e.g., <code>TC</code> → <code>C;T</code>).</li>
      <li><strong>Sample Sheet:</strong> <em>773 Turkish WGS Samples — Ethnicity Prediction | Casper</em> (<code>sample_sheet.xlsx</code>), supplying group labels, Kars et al. <code>PaperID</code> codes (<code>TR-B/W/N/C/S/E/U</code>), sex, Y-DNA / YFull terminal SNPs, mtDNA, GEDmatch kits, Dodecad-K12b percentages, and original Oracle notes.</li>
      <li><strong>G25 Reference Panel:</strong> <em>Moriopoulos Collection 2026 — Moderns Only (No Sims)</em> (${m.moriopoulos_refs.toLocaleString()} scaled Global25 modern population averages), of which <strong>${m.geocoded_turkey_refs}</strong> are anchored to Turkish provinces and <strong>${m.geocoded_external_refs}</strong> to neighboring Balkan, Cypriot, Crimean, Caucasian, Iranian, Iraqi, and Levantine regions.</li>
    </ul>

    <h3>2. Geographic Placement Strategy</h3>
    <ul>
      <li><strong>Explicit GEDmatch IBD &amp; plate tags (12 samples; High confidence):</strong> Documented province-level GEDmatch IBD notes (e.g., Kayseri, Kastamonu, Tunceli, Erzurum, Ahıska/Ardahan) and YFull plate tag <code>TUR [TR-38]</code> (<code>SRS8752318</code>, Kayseri) take first priority, and all 3 documented first-degree relative pairs (<code>SRS8752160/SRS8752538</code>, <code>SRS8752829/SRS8752732</code>, <code>SRS8752329/SRS8752330</code>) are co-located in the same province.</li>
      <li><strong>Conclusive PaperID macro-region (289 unique samples):</strong> Samples carrying <code>TR-B</code> (Balkan/Thrace), <code>TR-W</code> (West), <code>TR-N</code> (North), <code>TR-C</code> (Central), <code>TR-S</code> (South), or <code>TR-E</code> (East) are constrained inside that macro-region and assigned directly to the exact province of their closest raw Euclidean Moriopoulos G25 in-region reference (zero sample-size bias and zero cross-province midpoint drift). Eight unmistakable cross-Turkey internal migrants (where forcing <code>PaperID</code> incurs a severe G25 penalty &gt;0.025 and distance &gt;0.055 outside the group's home region — e.g., Laz/Pontic Eastern Black Sea sampled in <code>TR-W</code>, Balkan Turks in <code>TR-S/C/N</code>, Roma in <code>TR-W</code>, Caucasian in <code>TR-B</code>) are placed in their genetic ancestral region and transparently badged <code>PaperID TR-X → Genetic TR-Y</code>.</li>
      <li><strong>Unknown / unlabeled samples (484 samples):</strong> Samples with <code>TR-U</code> or no <code>PaperID</code> are placed at the exact province of their closest family-compatible raw Euclidean Moriopoulos G25 reference inside Türkiye (including dedicated Karapapakh Kars/Iğdır/Ardahan and Istanbul/Balıkesir Balkan references). Diaspora/border groups lacking in-Turkey provincial reference coverage (East Thrace Rumelian/Albanian/Bosnian, Crimean Tatar/Nogai, North Caucasian, Cypriot, Roma, Alawite, Iraqi/Syrian) are anchored cleanly across their characteristic settlement provinces on the Turkey view and shown at their closest global/neighboring population when <em>Broader ancestral framing</em> is enabled.</li>
      <li><strong>Mixed samples:</strong> Placed at their closest in-Turkey Moriopoulos G25 reference (or constrained to <code>PaperID</code> / IBD note when known) without distorting across unrelated midpoint provinces, and marked <em>low confidence</em>.</li>
    </ul>

    <h3>3. Held-Out Cross-Validation (Hiding PaperID)</h3>
    <p>Evaluating the unconstrained Moriopoulos placement rule on all <strong>${cv.n}</strong> unique samples that carry a conclusive <code>TR-B/W/N/C/S/E</code> code (masking their <code>PaperID</code>):</p>
    <table class="cv-table">
      <thead><tr><th>True Paper Region</th><th>n</th><th>Exact Match</th><th>Exact or Adjacent</th></tr></thead>
      <tbody>
        ${rows}
        <tr style="font-weight:700;background:var(--surface-alt)"><td>Total</td><td>${cv.n}</td><td>${cv.exact} (${cv.exact_pct}%)</td><td>${cv.adjacent} (${cv.adjacent_pct}%)</td></tr>
      </tbody>
    </table>

    <h3>4. Important Caveats</h3>
    <ul>
      <li>Anatolian Turkish cohorts from Western (<code>TR-W</code>), Central (<code>TR-C</code>), and Southern (<code>TR-S</code>) Türkiye share substantial genetic overlap, so inferred province assignments for unlabeled individuals are probabilistic proxies, not documented birthplaces. Use the <strong>TR-X Only</strong> filter whenever you want strictly paper-labeled macro-regions.</li>
      <li>Duplicate rows in the source Google Sheet for <code>SRS8752294</code> and <code>SRS8752266</code> were deduplicated to their primary entry matching the dataset filename. <code>Case_LP6008176-DNA_D11</code> is absent from the sheet. Twelve samples whose lab-ID match was flagged uncertain carry an <code>LP…_SRS…</code> prefix in <code>G25_coordinates.txt</code> and a badge in the Sample tab.</li>
      <li><strong>Smooth IDW</strong> mode renders a distance-weighted Gaussian kernel (bandwidth σ) over sample alleles/genotypes; sparse zones interpolate smoothly between neighboring dots, so inspect the sample overlay and region 95% Wilson CIs alongside the surface.</li>
    </ul>

    ${state.pgsData ? `
    <h3>5. Polygenic Scores — ${state.pgsData.traits.length} Traits Across ${PGS_CAT_ORDER.length} Categories</h3>
    <p>All ${state.pgsData.traits.length} polygenic scores are precomputed offline against all 773 Kars et al. 2021 genomes (bundled statically in <code>data/pgs.json</code>) and organized into five categories:</p>
    <ul>
      <li><strong>Physical (4):</strong> Heel BMD, Morning Person (Chronotype), and BMI combine standardized Weissbrod et al. <em>Nat Genet</em> 2022 UKBB 3-model ensembles (<code>BOLT-LMM + SBayesR + PolyFun-pred</code>); Adult Height uses Yengo et al. <em>Nature</em> 2022 GIANT 5.4M multi-ancestry weights (<code>PGS002802</code>).</li>
      <li><strong>Coloration &amp; Appearance (5):</strong> Eye Color (Lighter / Blue) uses the exact published 6-SNP <strong>HIrisPlex-S / IrisPlex</strong> multinomial logistic regression model (Walsh et al. 2011; Chaitanya et al. 2018: <code>rs12913832</code>, <code>rs1800407</code>, <code>rs12896399</code>, <code>rs16891982</code>, <code>rs1393350</code>, <code>rs12203592</code>). Lighter Hair Pigmentation, Skin Tanning Ease, and Male Pattern Baldness (sign-inverted from UKBB Balding Type 1 = no hair loss and cross-checked <em>r</em> = +0.76 vs Privé <code>PGS003558</code>) use Weissbrod 2022 3-model ensembles. Skin Color (Lightness) uses Privé 2022 UKBB Field 1717 LDpred2 (<code>PGS002110</code>, inverted) augmented with <code>SLC24A5 rs1426654</code>. Hair and Skin probability bars display ordered-probit Bayes posteriors derived from each trait's PGS (<em>r</em> = 0.66 and <em>r</em> = 0.50) under Anatolian priors.</li>
      <li><strong>Cognitive &amp; Education (3):</strong> Educational Attainment uses Chen et al. <em>Nat Hum Behav</em> 2024 cross-ancestry EUR+EAS meta-analysis (<code>GCST90296499</code>, N=932k; SSGAC 766k EUR excl. 23andMe + 165k EAS); Intelligence uses Van den Berg et al. <em>Nat Genet</em> 2026 combined UKBB Fluid Intelligence + COGENT (Zenodo 21167984, N=490k); Non-Cognitive EA Skills uses Demange et al. <em>Nat Genet</em> 2021 GWAS-by-subtraction (<code>GCST90011874</code>, N=511k), all adjusted via 5-chain block-wise <code>LDpred2-auto</code> (orthogonality verified: <em>r</em> = +0.62 EA–Intelligence, +0.60 EA–NonCog, +0.03 Intelligence–NonCog).</li>
      <li><strong>Personality (5):</strong> All five Big Five traits (Neuroticism N=1.10M, Extraversion N=619k, Openness N=568k, Conscientiousness N=608k, Agreeableness N=568k) use the official Schwaba et al. <em>Nature</em> 2026 ReGPC EUR <code>SBayesR</code> polygenic index weights (OSF <code>hgnsm</code>; Neuroticism cross-checked <em>r</em> = +0.62 vs Weissbrod <code>PGS002708</code>).</li>
      <li><strong>Psychiatric &amp; Behavioral (10):</strong> Eight European PGC / Genomic SEM GWAS releases adjusted via 5-chain block-wise <code>LDpred2-auto</code> (PSD distance-tapered local LD, ≤350 kb), plus PGS Catalog <code>PGS002790</code> (SDPR ASD) and a 4-indicator open composite for Externalizing Behavior (Risk <code>PGS000205</code> + Alcohol <code>PGS000201</code> + Smoking <code>PGS003360</code> + Demontis 2023 ADHD).</li>
    </ul>
    <table class="cv-table">
      <thead><tr><th>Category &amp; Trait</th><th>SNPs</th><th>EUR R²</th><th>G25 R²</th><th>Source</th></tr></thead>
      <tbody>${PGS_CAT_ORDER.map((cat) => {
        const grp = state.pgsData.traits.filter((t) => t.category === cat);
        return `<tr style="background:var(--surface-alt);font-weight:700"><td colspan="5">${esc(cat)} (${grp.length})</td></tr>` +
          grp.map((t) => `<tr><td><strong>${esc(t.short)}</strong> · ${esc(t.name)}</td><td>${t.matched_snps.toLocaleString()}</td><td>~${Math.round(t.eur_r2 * 100)}%</td><td>${(t.ancestry_r2 * 100).toFixed(1)}%</td><td>${esc(t.source)}</td></tr>`).join("");
      }).join("")}</tbody>
    </table>
    <p style="margin-top:8px"><strong>Ancestry &amp; portability caveat:</strong> All scores are standardized within the 773 Kars et al. samples (mean 0, SD 1) and trained primarily on European cohorts. Top-10 G25 ancestry axes explain <strong>0.8%–18.4%</strong> of raw PGS variance across Türkiye — reflecting real pigmentation &amp; height clines as well as drift, population stratification, and LD portability artifacts for cognitive, personality, and psychiatric traits. Toggle <em>Regress out top-10 G25 ancestry axes</em> to inspect ancestry-residualized scores, and use <em>Shrunk (r·z SD)</em> to view reliability-attenuated expectations and 50% intervals.</p>` : ""}`;
}

// Pan & zoom pointer wiring
let isDragging = false;
let didDrag = false;
let dragStart = [0, 0, 0, 0];

function wirePanZoom() {
  const stage = $("map-stage");
  stage.addEventListener("pointerdown", (ev) => {
    if (ev.button !== 0 || ev.target.closest(".map-toolbar,.legend-card,.map-banner")) return;
    isDragging = true;
    didDrag = false;
    dragStart = [ev.clientX, ev.clientY, state.view.tx, state.view.ty];
    stage.classList.add("dragging");
  });
  window.addEventListener("pointermove", (ev) => {
    if (!isDragging) return;
    const dx = ev.clientX - dragStart[0];
    const dy = ev.clientY - dragStart[1];
    if (Math.hypot(dx, dy) > 4) didDrag = true;
    if (!didDrag) return;
    state.view.tx = dragStart[2] + dx;
    state.view.ty = dragStart[3] + dy;
    const g = $("map-transform-group");
    if (g) g.setAttribute("transform", `translate(${state.view.tx.toFixed(2)},${state.view.ty.toFixed(2)}) scale(${state.view.scale.toFixed(4)})`);
    $("surface-canvas").style.transform = `translate(${dx.toFixed(1)}px,${dy.toFixed(1)}px)`;
    hideTooltip();
  });
  window.addEventListener("pointerup", () => {
    if (!isDragging) return;
    isDragging = false;
    stage.classList.remove("dragging");
    if (didDrag) {
      renderMapSVG();
      setTimeout(() => { didDrag = false; }, 20);
    }
  });
  let wheelTimer = null;
  stage.addEventListener("wheel", (ev) => {
    ev.preventDefault();
    const rect = stage.getBoundingClientRect();
    const mx = ev.clientX - rect.left;
    const my = ev.clientY - rect.top;
    const factor = ev.deltaY < 0 ? 1.24 : 1 / 1.24;
    zoomAt(mx, my, factor);
    clearTimeout(wheelTimer);
    wheelTimer = setTimeout(() => renderMapSVG(), 90);
  }, { passive: false });
}

function zoomAt(cx, cy, factor, immediate = false) {
  const v = state.view;
  const next = Math.max(0.85, Math.min(10, v.scale * factor));
  const ratio = next / v.scale;
  v.tx = cx - (cx - v.tx) * ratio;
  v.ty = cy - (cy - v.ty) * ratio;
  v.scale = next;
  const g = $("map-transform-group");
  if (g) g.setAttribute("transform", `translate(${v.tx.toFixed(2)},${v.ty.toFixed(2)}) scale(${v.scale.toFixed(4)})`);
  if (immediate) renderMapSVG();
}

function wireControls() {
  // Top-level Single SNP vs Polygenic (10) mode switch
  document.querySelectorAll("[data-view]").forEach((btn) => {
    btn.addEventListener("click", () => setViewMode(btn.dataset.view));
  });
  document.querySelectorAll("[data-pgs-scale]").forEach((btn) => {
    btn.addEventListener("click", () => {
      state.pgsScale = btn.dataset.pgsScale;
      document.querySelectorAll("[data-pgs-scale]").forEach((b) => b.classList.toggle("active", b === btn));
      updateAll();
    });
  });
  $("chk-pgs-adj").addEventListener("change", (ev) => {
    state.pgsAdj = ev.target.checked;
    updateAll();
  });

  // Search form & autocomplete
  const input = $("snp-input");
  const dd = $("search-dropdown");
  let acTimer = null;
  $("snp-search-form").addEventListener("submit", (ev) => {
    ev.preventDefault();
    loadSnp(input.value);
  });
  input.addEventListener("input", () => {
    clearTimeout(acTimer);
    const q = input.value.trim();
    if (q.length < 3) {
      dd.classList.add("hidden");
      return;
    }
    acTimer = setTimeout(async () => {
      try {
        const res = { results: await staticStore.search(q, 12) };
        if (!res.results || !res.results.length) {
          dd.classList.add("hidden");
          return;
        }
        dd.innerHTML = res.results
          .map((r) => `<button type="button" class="search-opt" data-rs="${esc(r.rsid)}"><span class="rs">${esc(r.rsid)}</span><span class="pos">chr${r.chrom}:${r.pos.toLocaleString()}</span></button>`)
          .join("");
        dd.classList.remove("hidden");
        dd.querySelectorAll(".search-opt").forEach((btn) => {
          btn.addEventListener("click", () => loadSnp(btn.dataset.rs));
        });
      } catch {
        dd.classList.add("hidden");
      }
    }, 110);
  });
  document.addEventListener("click", (ev) => {
    if (!ev.target.closest(".search-wrap")) dd.classList.add("hidden");
    if (!ev.target.closest("#sample-find-input,#sample-find-list")) $("sample-find-list").classList.add("hidden");
  });

  // Metric mode segmented
  document.querySelectorAll("[data-mode]").forEach((btn) => {
    btn.addEventListener("click", () => {
      const prevMode = state.mode;
      const nextMode = btn.dataset.mode;
      state.mode = nextMode;
      document.querySelectorAll("[data-mode]").forEach((b) => b.classList.toggle("active", b === btn));
      if (state.snp) {
        if (nextMode === "genotype" && prevMode !== "genotype") {
          const hom = state.target + state.target;
          state.target = state.snp.gt_counts[hom] ? hom : Object.keys(state.snp.gt_counts).sort()[0];
        } else if (nextMode !== "genotype" && prevMode === "genotype") {
          state.target = state.target[state.target.length - 1];
        }
      }
      updateAll();
    });
  });

  // Layer grid
  document.querySelectorAll("[data-layer]").forEach((btn) => {
    btn.addEventListener("click", () => {
      state.layer = btn.dataset.layer;
      document.querySelectorAll("[data-layer]").forEach((b) => b.classList.toggle("active", b === btn));
      $("ctrl-sigma").classList.toggle("hidden", state.layer !== "surface");
      $("ctrl-minn").classList.toggle("hidden", state.layer !== "prov81");
      renderMapSVG();
      renderSummaryCharts();
    });
  });

  $("sigma-slider").addEventListener("input", (ev) => {
    state.sigmaKm = Number(ev.target.value);
    $("sigma-val").textContent = `${state.sigmaKm} km`;
    renderMapSVG();
  });
  $("minn-slider").addEventListener("input", (ev) => {
    state.minN = Number(ev.target.value);
    $("minn-val").textContent = String(state.minN);
    renderMapSVG();
  });

  $("chk-dots").addEventListener("change", (ev) => { state.showDots = ev.target.checked; renderMapSVG(); });
  $("chk-labels").addEventListener("change", (ev) => { state.showLabels = ev.target.checked; renderMapSVG(); });
  $("chk-ancestral").addEventListener("change", (ev) => {
    state.ancestral = ev.target.checked;
    computeBaseTransform();
    resetZoom();
    updateAll();
  });

  // Filters
  document.querySelectorAll("[data-basis]").forEach((btn) => {
    btn.addEventListener("click", () => {
      state.basis = btn.dataset.basis;
      document.querySelectorAll("[data-basis]").forEach((b) => b.classList.toggle("active", b === btn));
      updateAll();
    });
  });
  $("group-select").addEventListener("change", (ev) => { state.group = ev.target.value; updateAll(); });
  $("sex-select").addEventListener("change", (ev) => { state.sex = ev.target.value; updateAll(); });
  $("conf-select").addEventListener("change", (ev) => { state.conf = ev.target.value; updateAll(); });
  $("chk-relatives").addEventListener("change", (ev) => { state.includeRel = ev.target.checked; updateAll(); });
  $("btn-reset-filters").addEventListener("click", () => {
    state.basis = "all";
    state.regions.clear();
    state.group = "all";
    state.sex = "all";
    state.conf = "all";
    state.includeRel = true;
    document.querySelectorAll("[data-basis]").forEach((b) => b.classList.toggle("active", b.dataset.basis === "all"));
    document.querySelectorAll(".reg-chip").forEach((c) => c.classList.remove("active"));
    $("group-select").value = "all";
    $("sex-select").value = "all";
    $("conf-select").value = "all";
    $("chk-relatives").checked = true;
    updateAll();
  });

  // Map toolbar
  $("btn-scale-mode").addEventListener("click", (ev) => {
    state.autoScale = !state.autoScale;
    ev.currentTarget.textContent = state.autoScale ? "Auto scale" : (state.viewMode === "pgs" ? "Fixed SD" : "0–100%");
    ev.currentTarget.classList.toggle("active", !state.autoScale);
    renderMapSVG();
    renderSummaryCharts();
  });
  $("btn-palette").addEventListener("click", (ev) => {
    state.paletteKey = state.paletteKey === "terracotta" ? "teal" : "terracotta";
    ev.currentTarget.textContent = activePalette().name;
    renderMapSVG();
    renderSummaryCharts();
  });
  $("btn-zoom-in").addEventListener("click", () => zoomAt(state.view.width / 2, state.view.height / 2, 1.4, true));
  $("btn-zoom-out").addEventListener("click", () => zoomAt(state.view.width / 2, state.view.height / 2, 1 / 1.4, true));
  $("btn-zoom-reset").addEventListener("click", () => { resetZoom(); renderMapSVG(); });
  $("btn-export-png").addEventListener("click", exportPNG);
  $("btn-export-csv").addEventListener("click", exportCSV);

  // Tabs & inspector controls
  document.querySelectorAll(".tab-btn").forEach((b) => {
    b.addEventListener("click", () => activateTab(b.dataset.tab));
  });
  $("btn-sort-groups").addEventListener("click", () => {
    state.groupSortByFreq = !state.groupSortByFreq;
    renderSummaryCharts();
  });
  $("table-filter").addEventListener("input", renderTable);
  $("table-sort").addEventListener("change", renderTable);

  $("sample-find-input").addEventListener("input", (ev) => {
    const q = ev.target.value.trim().toLowerCase();
    const box = $("sample-find-list");
    if (q.length < 2) { box.classList.add("hidden"); return; }
    const hits = state.samples.filter(
      (s) =>
        s.id.toLowerCase().includes(q) ||
        (s.lab && s.lab.toLowerCase().includes(q)) ||
        (s.pid && s.pid.toLowerCase().includes(q)) ||
        (s.ged && s.ged.toLowerCase().includes(q))
    ).slice(0, 10);
    if (!hits.length) { box.classList.add("hidden"); return; }
    box.innerHTML = hits
      .map((s) => `<button type="button" data-sid="${s.id}"><span style="font-family:var(--font-mono);font-weight:600">${esc(s.id)}</span><span style="color:var(--muted)">${esc(s.pid || s.prov_name)}</span></button>`)
      .join("");
    box.classList.remove("hidden");
    box.querySelectorAll("button").forEach((b) => {
      b.addEventListener("click", () => {
        box.classList.add("hidden");
        selectSample(b.dataset.sid, false);
      });
    });
  });

  // Methodology modal
  const modal = $("modal-methodology");
  $("btn-methodology").addEventListener("click", () => modal.classList.remove("hidden"));
  modal.querySelectorAll("[data-close='modal']").forEach((x) => x.addEventListener("click", () => modal.classList.add("hidden")));
  window.addEventListener("keydown", (ev) => {
    if (ev.key === "Escape") modal.classList.add("hidden");
  });

  let resizeTimer = null;
  const ro = new ResizeObserver(() => {
    clearTimeout(resizeTimer);
    resizeTimer = setTimeout(() => {
      computeBaseTransform();
      requestAnimationFrame(() => renderMapSVG());
    }, 60);
  });
  ro.observe($("map-stage"));
}

async function init() {
  const [boot, trGeo, nbGeo, pgs] = await Promise.all([
    fetch("./data/bootstrap.json").then((r) => r.json()),
    fetch("./data/geo/tr-provinces.geojson").then((r) => r.json()),
    fetch("./data/geo/neighbors.geojson").then((r) => r.json()),
    fetch("./data/pgs.json").then((r) => (r.ok ? r.json() : null)).catch(() => null),
    staticStore.loadDirs(),
  ]);
  state.meta = boot.meta;
  state.samples = boot.samples;
  state.provincesGeo = trGeo;
  state.neighborsGeo = nbGeo;
  if (pgs && pgs.traits) {
    state.pgsData = pgs;
    for (const t of pgs.traits) state.pgsMap.set(t.key, t);
    if (!state.pgsMap.has(state.pgsKey) && pgs.traits.length) state.pgsKey = pgs.traits[0].key;
    const catDefs = [
      { key: "all", label: "All", short: "All", count: pgs.traits.length },
      ...PGS_CAT_ORDER.map((c) => ({
        key: c,
        label: c,
        short: PGS_CAT_SHORT[c],
        count: pgs.traits.filter((t) => t.category === c).length,
      })),
    ];
    const pStrip = $("pgs-strip");
    pStrip.innerHTML = catDefs
      .map((c) => `<button type="button" class="cat-tab${c.key === state.pgsCategory ? " active" : ""}" role="tab" aria-selected="${c.key === state.pgsCategory ? "true" : "false"}" data-pgs-cat="${esc(c.key)}"><span>${esc(c.label)}</span><span class="cat-cnt">${c.count}</span></button>`)
      .join("");
    pStrip.querySelectorAll(".cat-tab").forEach((ch) => {
      ch.addEventListener("click", () => selectPgsCategory(ch.dataset.pgsCat));
    });
    const pPills = $("pgs-cat-pills");
    if (pPills) {
      pPills.innerHTML = catDefs
        .map((c) => `<button type="button" class="pgs-cat-pill-btn${c.key === state.pgsCategory ? " active" : ""}" role="tab" aria-selected="${c.key === state.pgsCategory ? "true" : "false"}" data-pgs-cat="${esc(c.key)}">${esc(c.short)} (${c.count})</button>`)
        .join("");
      pPills.querySelectorAll(".pgs-cat-pill-btn").forEach((ch) => {
        ch.addEventListener("click", () => selectPgsCategory(ch.dataset.pgsCat));
      });
    }
  } else {
    const pgsBtn = document.querySelector("[data-view='pgs']");
    if (pgsBtn) pgsBtn.classList.add("hidden");
  }

  // Populate quick presets in topbar
  const strip = $("preset-strip");
  for (const p of boot.meta.presets) {
    state.presetMap.set(p.rsid.toLowerCase(), p);
  }
  const shortTag = (lbl) => lbl.split("·")[0].trim();
  strip.innerHTML = boot.meta.presets
    .slice(0, 3)
    .map((p) => `<button type="button" class="preset-chip" data-rsid="${p.rsid}" title="${esc(p.label)} (chr${p.chrom}:${p.pos.toLocaleString()}, ${p.allele}=${(p.freq * 100).toFixed(1)}%)"><strong>${p.rsid}</strong>${esc(shortTag(p.label))}</button>`)
    .join("");
  strip.querySelectorAll(".preset-chip").forEach((ch) => {
    ch.addEventListener("click", () => loadSnp(ch.dataset.rsid));
  });

  // Populate macro-region filter chips
  const rc = $("region-chips");
  rc.innerHTML = KARS_ORDER.map(
    (r) => `<button type="button" class="reg-chip" data-reg="${r}"><span>TR-${r}</span><span class="c">${boot.meta.assigned_region_counts[r] || 0}</span></button>`
  ).join("");
  rc.querySelectorAll(".reg-chip").forEach((ch) => {
    ch.addEventListener("click", () => toggleRegionFilter(ch.dataset.reg));
  });

  // Populate genetic group select
  const sel = $("group-select");
  sel.innerHTML =
    `<option value="all">All groups (${boot.meta.n_samples})</option>` +
    boot.meta.groups.map((g) => `<option value="${g.key}">${esc(g.label)} (${g.count})</option>`).join("");

  renderMethodology();
  wireControls();
  wirePanZoom();
  computeBaseTransform();

  const params = new URLSearchParams(window.location.search);
  const initialSnp = params.get("snp") || "rs4307059";
  await loadSnp(initialSnp);
  if (params.get("view") === "pgs" && state.pgsData) {
    const catParam = params.get("cat");
    if (catParam && (catParam === "all" || PGS_CAT_ORDER.includes(catParam))) {
      state.pgsCategory = catParam;
      state.pgsSampleCat = catParam;
    }
    if (params.get("pgs") && state.pgsMap.has(params.get("pgs").toUpperCase())) {
      state.pgsKey = params.get("pgs").toUpperCase();
    }
    setViewMode("pgs");
  }
}

init().catch((err) => {
  console.error(err);
  $("banner-metric").textContent = "Failed to initialize atlas";
  $("banner-scope").textContent = err.message;
});
