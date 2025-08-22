const fs = require('fs');

// ---------- Utilities: BigInt GCD & Fraction (BigInt rational) ----------
function bigIntAbs(a) { return a < 0n ? -a : a; }
function bigIntGcd(a, b) {
  a = bigIntAbs(a); b = bigIntAbs(b);
  while (b !== 0n) { const t = a % b; a = b; b = t; }
  return a;
}

class Fraction {
  constructor(n, d = 1n) {
    if (d === 0n) throw new Error('Zero denominator');
    // normalize sign to denominator > 0
    if (d < 0n) { n = -n; d = -d; }
    const g = bigIntGcd(n, d);
    this.n = n / g;
    this.d = d / g;
  }
  add(other) {
    const n = this.n * other.d + other.n * this.d;
    const d = this.d * other.d;
    return new Fraction(n, d);
  }
  sub(other) {
    const n = this.n * other.d - other.n * this.d;
    const d = this.d * other.d;
    return new Fraction(n, d);
  }
  mul(other) {
    return new Fraction(this.n * other.n, this.d * other.d);
  }
  div(other) {
    if (other.n === 0n) throw new Error('Division by zero');
    return new Fraction(this.n * other.d, this.d * other.n);
  }
  eq(other) { return this.n === other.n && this.d === other.d; }
  isInteger() { return this.d === 1n; }
  toString() { return `${this.n}/${this.d}`; }
  toPretty() { return this.isInteger() ? this.n.toString() : `${this.n}/${this.d}`; }
}

// ---------- Base decoding to BigInt (2..36) ----------
function charToVal(c) {
  if (c >= '0' && c <= '9') return c.charCodeAt(0) - 48;
  if (c >= 'a' && c <= 'z') return 10 + (c.charCodeAt(0) - 97);
  if (c >= 'A' && c <= 'Z') return 10 + (c.charCodeAt(0) - 65);
  return -1;
}
function decodeBaseToBigInt(str, base) {
  if (base < 2 || base > 36) throw new Error(`Unsupported base: ${base}`);
  let v = 0n;
  const B = BigInt(base);
  for (const ch of str.trim()) {
    if (ch === '+' || ch === '-') throw new Error('Signed digits not supported');
    const d = charToVal(ch);
    if (d < 0 || d >= base) throw new Error(`Digit "${ch}" out of range for base ${base}`);
    v = v * B + BigInt(d);
  }
  return v;
}

// ---------- Lagrange interpolation at x=0 (constant term c = f(0)) ----------
/**
 * points: Array<{x: BigInt, y: BigInt}>
 * returns Fraction (BigInt rational) representing f(0)
 */
function lagrangeAtZero(points) {
  let c = new Fraction(0n, 1n);
  const m = points.length;
  for (let i = 0; i < m; i++) {
    const xi = points[i].x;
    const yi = points[i].y;

    // l_i(0) = Π_{j != i} (0 - xj) / (xi - xj)
    let numer = new Fraction(1n, 1n);
    let denom = new Fraction(1n, 1n);
    for (let j = 0; j < m; j++) if (j !== i) {
      numer = numer.mul(new Fraction(-points[j].x, 1n));
      denom = denom.mul(new Fraction(xi - points[j].x, 1n));
    }
    const li0 = numer.div(denom);
    c = c.add(new Fraction(yi, 1n).mul(li0));
  }
  return c;
}

// ---------- Combinations (k-combinations of indices [0..n-1]) ----------
function* combinationsIndices(n, k) {
  const idx = Array.from({ length: k }, (_, i) => i);
  while (true) {
    yield idx.slice();
    let i = k - 1;
    while (i >= 0 && idx[i] === i + n - k) i--;
    if (i < 0) break;
    idx[i]++;
    for (let j = i + 1; j < k; j++) idx[j] = idx[j - 1] + 1;
  }
}

// ---------- Solve one file ----------
function solveFile(path, verifyAllCombos = false) {
  const raw = fs.readFileSync(path, 'utf8');
  const data = JSON.parse(raw);

  const n = Number(data.keys.n);
  const k = Number(data.keys.k);

  // collect points
  const points = [];
  for (const key of Object.keys(data)) {
    if (key === 'keys') continue;
    const x = BigInt(key);
    const base = Number(data[key].base);
    const enc = String(data[key].value);
    const y = decodeBaseToBigInt(enc, base);
    points.push({ x, y });
  }
  // sort by x
  points.sort((a, b) => (a.x < b.x ? -1 : a.x > b.x ? 1 : 0));

  // Primary compute with first k points
  const primaryPoints = points.slice(0, k);
  const cPrimary = lagrangeAtZero(primaryPoints);

  const result = {
    n, k, degree: k - 1,
    points,
    cPrimary,
    consistent: true,
    modeC: cPrimary,
    modeCount: 1,
    totalCombos: 1,
    outlierReport: [] // [{x: BigInt, disagreeCount: number}]
  };

  if (!verifyAllCombos || points.length === k) {
    return result;
  }

  // Verify across all C(n,k) subsets: collect counts of c
  const counts = new Map(); // key: fraction string, value: { frac: Fraction, count: number }
  let total = 0;

  for (const comb of combinationsIndices(points.length, k)) {
    const subset = comb.map(i => points[i]);
    const c = lagrangeAtZero(subset);
    const keyStr = c.toString();
    if (!counts.has(keyStr)) counts.set(keyStr, { frac: c, count: 0 });
    counts.get(keyStr).count++;
    total++;
  }

  // Choose mode c (prefer integer in tie, else smallest denominator, then smallest numeric value)
  let bestCount = 0;
  let candidates = [];
  for (const { frac, count } of counts.values()) {
    if (count > bestCount) {
      bestCount = count;
      candidates = [frac];
    } else if (count === bestCount) {
      candidates.push(frac);
    }
  }
  function chooseBest(fracs) {
    const ints = fracs.filter(f => f.d === 1n);
    if (ints.length > 0) {
      // smallest integer (to be deterministic)
      ints.sort((a, b) => (a.n < b.n ? -1 : a.n > b.n ? 1 : 0));
      return ints[0];
    }
    // else: smallest denominator, then smallest numeric value n/d
    fracs.sort((a, b) => {
      if (a.d !== b.d) return a.d < b.d ? -1 : 1;
      // compare a.n/a.d vs b.n/b.d by cross multiplication
      const lhs = a.n * b.d;
      const rhs = b.n * a.d;
      if (lhs < rhs) return -1;
      if (lhs > rhs) return 1;
      return 0;
    });
    return fracs[0];
  }
  const modeC = chooseBest(candidates);

  // Outlier report: how often each point appears in a subset that DOESN'T yield modeC
  const disagreeCounts = Array(points.length).fill(0);
  for (const comb of combinationsIndices(points.length, k)) {
    const subset = comb.map(i => points[i]);
    const c = lagrangeAtZero(subset);
    if (!c.eq(modeC)) {
      for (const i of comb) disagreeCounts[i]++;
    }
  }

  result.consistent = (counts.size === 1);
  result.modeC = modeC;
  result.modeCount = bestCount;
  result.totalCombos = total;
  result.outlierReport = points.map((p, i) => ({ x: p.x, disagreeCount: disagreeCounts[i] }))
                               .sort((a, b) => b.disagreeCount - a.disagreeCount);
  return result;
}

// ---------- CLI ----------
(function main() {
  const [,, filePath, flag] = process.argv;
  if (!filePath) {
    console.error('Usage: node solve.js <input.json> [--verify]');
    process.exit(1);
  }
  const verify = flag === '--verify';

  try {
    const R = solveFile(filePath, verify);

    console.log(`File: ${filePath}`);
    console.log(`n = ${R.n}, k = ${R.k}, degree m = ${R.degree}\n`);

    console.log('Decoded points (x, y):');
    for (const p of R.points) {
      console.log(`  (${p.x.toString()}, ${p.y.toString()})`);
    }
    console.log('');

    console.log(`Primary c (using first k points) = ${R.cPrimary.toPretty()}`);

    if (R.points.length === R.k || !verify) {
      if (R.points.length === R.k) {
        console.log('All points used exactly once (n == k).');
      } else {
        console.log('(Skipped subset verification; pass --verify to analyze all k-subsets.)');
      }
      return;
    }

    if (R.consistent) {
      console.log('All combinations consistent.');
      console.log(`Secret C = ${R.modeC.toPretty()}`);
    } else {
      console.log('\nDetected multiple C values across subsets.');
      console.log(`Mode C = ${R.modeC.toPretty()} (appears in ${R.modeCount} of ${R.totalCombos} subsets)`);
      console.log('\nPotential outliers (higher count = more suspicious):');
      for (const { x, disagreeCount } of R.outlierReport) {
        console.log(`  x = ${x.toString()} -> in disagreeing subsets: ${disagreeCount}`);
      }
    }
  } catch (e) {
    console.error('Error:', e.message);
    process.exit(2);
  }
})();