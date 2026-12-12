/* Streaming port of mmd/detector.py for use on the phone.
 *
 * Feed samples one at a time with push(); it returns a decision object every
 * `hop` seconds (else null). Feed GPS fixes with addGps() right after the
 * sensor sample that has the same time. Every number here mirrors the Python
 * version; web/parity_test.js checks that both give the same decisions.
 *
 * Units: acceleration m/s^2 including gravity, rotation rate rad/s, both in
 * the phone frame (x right, y top of screen, z out of the screen). Time in
 * seconds on the sensor clock.
 */
(function (root) {
  'use strict';

  var G = 9.81;
  var DEG = 180 / Math.PI;

  var DEFAULTS = {
    hop: 0.1, tauUp: 8.0, gateRate: 0.1, gateAcc: 0.4,
    shortWin: 2.0, longWin: 6.0, excShortDeg: 6.0, excLongDeg: 5.0, yawAxisDeg: 25.0,
    joltWin: 1.5, joltThr: 2.5, joltFactor: 2.5,
    gpsDelay: 0.0, yawWin: 2.0, yawExcDeg: 5.0, minSpeed: 4.0, gpsMaxGap: 1.5,
    tapWin: 0.5, tapBaseWin: 10.0, tapRel: 3.0, tapPeak: 0.8, tapGyroPeak: 0.3,
    tapJoltRel: 2.0, tapMinTilt: 0.5, hold: 1.0,
    restDeg: 10.0, stillDeg: 1.5, stillTime: 8.0, maxQuiet: 30.0,
    yawSign: 1,          // +1, -1, or 'auto' (learn the sign of GPS course vs gyro yaw from turns)
    initUp: null         // optional [x, y, z] start value of the gravity filter
  };

  var REASONS = { 1: 'tilt', 2: 'slow_tilt', 4: 'yaw', 8: 'tap' };
  var STATES = { 0: 'car only', 1: 'human: moving', 2: 'human: holding' };

  /* 2nd-order Butterworth, same coefficients as scipy.signal.butter(2, fc, btype, fs=fs). */
  function butter2(kind, fc, fs) {
    var K = Math.tan(Math.PI * fc / fs), K2 = K * K, s2 = Math.SQRT2;
    var norm = 1 / (1 + s2 * K + K2);
    var b = kind === 'low' ? [K2 * norm, 2 * K2 * norm, K2 * norm] : [norm, -2 * norm, norm];
    return { b: b, a1: 2 * (K2 - 1) * norm, a2: (1 - s2 * K + K2) * norm };
  }

  /* Cascade of biquads in transposed direct form II, like scipy.signal.sosfilt. */
  function Filter(sections) {
    this.s = sections;
    this.z = sections.map(function () { return [0, 0]; });
  }
  Filter.prototype.step = function (x) {
    for (var k = 0; k < this.s.length; k++) {
      var c = this.s[k], z = this.z[k];
      var y = c.b[0] * x + z[0];
      z[0] = c.b[1] * x - c.a1 * y + z[1];
      z[1] = c.b[2] * x - c.a2 * y;
      x = y;
    }
    return x;
  };
  function band(lo, hi, fs) { return new Filter([butter2('high', lo, fs), butter2('low', hi, fs)]); }

  function median(arr) {
    var a = arr.slice().sort(function (x, y) { return x - y; });
    var m = a.length >> 1;
    return a.length % 2 ? a[m] : (a[m - 1] + a[m]) / 2;
  }

  function Detector(fs, opts) {
    var p = this.p = {};
    var k;
    for (k in DEFAULTS) p[k] = DEFAULTS[k];
    for (k in (opts || {})) p[k] = opts[k];
    this.fs = fs;
    this.dt = 1.0 / fs;
    this.ws = Math.trunc(p.shortWin * fs);
    this.wl = Math.trunc(p.longWin * fs);
    this.wj = Math.trunc(p.joltWin * fs);
    this.wt = Math.trunc(p.tapWin * fs);
    this.dly = Math.trunc(p.gpsDelay * fs);
    this.hop = Math.max(1, Math.trunc(p.hop * fs));
    this.kb = Math.trunc(p.tapBaseWin / p.hop);
    this.kh = Math.max(1, Math.round(p.hold / p.hop));
    this.ks = Math.max(1, Math.round(p.stillTime / p.hop));
    this.kq = Math.max(1, Math.round(Math.min(p.maxQuiet, 1e6) / p.hop));
    // memory state: 0 car only, 1 human moving, 2 human holding
    this.state = 0; this.quiet = 0; this.very = 0; this.rest = null;
    this.tanLim = Math.tan(p.yawAxisDeg / DEG);
    var N = this.N = this.wl + this.dly + 2;
    var names = ['gx', 'gy', 'gz', 'ux', 'uy', 'uz', 'wv', 'jolt', 'tn', 'tv', 'rock', 'psi', 'znl'];
    this.r = {};
    for (var n = 0; n < names.length; n++) this.r[names[n]] = new Float64Array(N);

    this.hp = new Filter([butter2('high', 0.5, fs)]);
    var hiTap = Math.min(25.0, 0.45 * fs), hiRock = Math.min(15.0, 0.45 * fs);
    this.fa = [band(3.0, hiTap, fs), band(3.0, hiTap, fs), band(3.0, hiTap, fs)];
    this.fr = [band(3.0, hiRock, fs), band(3.0, hiRock, fs), band(3.0, hiRock, fs)];

    this.i = -1;
    this.g = p.initUp ? p.initUp.slice() : null;
    this.psiSum = 0;
    // GPS samples that passed the speed check
    this.gt = []; this.gd = []; this.gsd = [];
    this.lastRaw = null; this.unwrapped = 0;
    this.yawSign = p.yawSign === 'auto' ? 0 : p.yawSign;
    this.signVotes = { plus: 0, minus: 0 };
    this.gAll = [];   // for 'auto' sign: [gyro psi, raw course psi] pairs
    // decision history
    this.hn = []; this.hv = []; this.hr = [];
    this.j = -1;
  }

  Detector.prototype.push = function (ax, ay, az, wx, wy, wz) {
    var p = this.p, dt = this.dt, i = ++this.i, N = this.N, r = this.r, q = i % N;
    if (!this.g) this.g = [ax, ay, az];
    var g = this.g;
    // gravity filter: rotate with the gyro, correct slowly from the accelerometer when calm
    var cx = wy * g[2] - wz * g[1], cy = wz * g[0] - wx * g[2], cz = wx * g[1] - wy * g[0];
    g[0] -= cx * dt; g[1] -= cy * dt; g[2] -= cz * dt;
    var an = Math.sqrt(ax * ax + ay * ay + az * az), wn = Math.sqrt(wx * wx + wy * wy + wz * wz);
    if (Math.abs(an - G) < p.gateAcc && wn < p.gateRate) {
      var kk = dt / p.tauUp;
      g[0] += kk * (ax - g[0]); g[1] += kk * (ay - g[1]); g[2] += kk * (az - g[2]);
    }
    var gn = Math.sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
    var ux = g[0] / gn, uy = g[1] / gn, uz = g[2] / gn;
    var wv = wx * ux + wy * uy + wz * uz;
    this.psiSum += wv;

    var jolt = Math.abs(this.hp.step(ax * ux + ay * uy + az * uz));
    var hx = this.fa[0].step(ax), hy = this.fa[1].step(ay), hz = this.fa[2].step(az);
    var tv = Math.abs(hx * ux + hy * uy + hz * uz);
    var nx = -uz * ux, ny = -uz * uy, nz = 1 - uz * uz;        // screen normal minus its vertical part
    var znl = Math.sqrt(nx * nx + ny * ny + nz * nz), d = Math.max(znl, 1e-9);
    var tn = Math.abs((hx * nx + hy * ny + hz * nz) / d);
    var rx = this.fr[0].step(wx), ry = this.fr[1].step(wy), rz = this.fr[2].step(wz);

    r.gx[q] = wx; r.gy[q] = wy; r.gz[q] = wz;
    r.ux[q] = ux; r.uy[q] = uy; r.uz[q] = uz; r.wv[q] = wv;
    r.jolt[q] = jolt; r.tn[q] = tn; r.tv[q] = tv; r.znl[q] = znl;
    r.rock[q] = Math.sqrt(rx * rx + ry * ry + rz * rz);
    r.psi[q] = this.psiSum * dt;

    var start = this.wl + this.dly;
    if (i >= start && (i - start) % this.hop === 0) return this._decide(i);
    return null;
  };

  /* GPS fix: time on the sensor clock (s), speed m/s, course degrees clockwise from north,
   * optional course accuracy in degrees. Call it right after push() of the sample at that time. */
  Detector.prototype.addGps = function (t, speed, courseDeg, courseSdDeg) {
    var p = this.p;
    if (!(isFinite(courseDeg) && speed >= p.minSpeed)) return;
    var gi = Math.round(t * this.fs);
    if (gi > this.i || gi < this.i - this.N + 1 || gi < 0) return;
    var raw = courseDeg / DEG;
    if (this.lastRaw === null) this.unwrapped = raw;
    else {
      var dd = raw - this.lastRaw;
      var m = ((dd + Math.PI) % (2 * Math.PI) + 2 * Math.PI) % (2 * Math.PI) - Math.PI;  // numpy.unwrap
      if (m === -Math.PI && dd > 0) m = Math.PI;
      if (Math.abs(dd) < Math.PI) m = dd;
      this.unwrapped += m;
    }
    this.lastRaw = raw;
    var sd = courseSdDeg != null && isFinite(courseSdDeg)
      ? courseSdDeg / DEG : Math.max(0.5 / DEG, 0.2 / Math.max(speed, 0.1));
    var psiGyro = this.r.psi[gi % this.N];
    if (this.p.yawSign === 'auto') this._learnSign(t, psiGyro, -this.unwrapped);
    var s = this.yawSign || 0;
    this.gt.push(t);
    this.gd.push(s ? psiGyro - s * -this.unwrapped : NaN);
    this.gsd.push(sd);
    // keep only what the long window can use
    while (this.gt.length > 2 && this.gt[1] < t - this.p.longWin - this.p.gpsDelay - 5) {
      this.gt.shift(); this.gd.shift(); this.gsd.shift();
    }
  };

  /* 'auto' sign: compare heading changes of gyro and GPS over 3 s spans with a clear turn. */
  Detector.prototype._learnSign = function (t, psiGyro, psiGps) {
    var a = this.gAll;
    a.push([t, psiGyro, psiGps]);
    while (a.length && a[0][0] < t - 3.5) a.shift();
    if (a.length < 3 || t - a[0][0] < 2.5) return;
    var dg = psiGyro - a[0][1], dp = psiGps - a[0][2];
    if (Math.abs(dp) < 15 / DEG || Math.abs(dg) < 15 / DEG) return;
    if (Math.abs(Math.abs(dg) - Math.abs(dp)) > 0.3 * Math.abs(dp)) return;
    if (dg * dp > 0) this.signVotes.plus++; else this.signVotes.minus++;
    var v = this.signVotes;
    if (v.plus >= 3 && v.plus >= 3 * v.minus) this.yawSign = 1;
    else if (v.minus >= 3 && v.minus >= 3 * v.plus) this.yawSign = -1;
    if (this.yawSign) { a.length = 0; }
  };

  Detector.prototype._yawExcess = function (t0, t1) {
    var gt = this.gt, gd = this.gd, gsd = this.gsd, gap = this.p.gpsMaxGap;
    var a = 0, b = 0, n = gt.length;
    while (a < n && gt[a] < t0) a++;
    b = a;
    while (b < n && gt[b] <= t1) b++;
    if (b - a < 2 || gt[a] - t0 > gap || t1 - gt[b - 1] > gap) return NaN;
    for (var k = a + 1; k < b; k++) if (gt[k] - gt[k - 1] > gap) return NaN;
    var best = -Infinity;
    for (k = a; k < b; k++) {
      if (!isFinite(gd[k])) return NaN;
      var e = Math.abs(gd[k] - gd[a]) - 3 * Math.sqrt(gsd[k] * gsd[k] + gsd[a] * gsd[a]);
      if (e > best) best = e;
    }
    return Math.max(best, 0) * DEG;
  };

  Detector.prototype._decide = function (i) {
    var p = this.p, r = this.r, N = this.N, dt = this.dt, wl = this.wl, ws = this.ws;
    var j = ++this.j;
    var te = (i - this.dly) * dt;
    var yawL = this._yawExcess(te - p.longWin, te);
    var yawS = this._yawExcess(te - p.yawWin, te);

    // tilt: rotation about horizontal axes, minus the part that follows the yaw rate
    var L = wl + 1, k, q;
    var tx = new Float64Array(L), ty = new Float64Array(L), tz = new Float64Array(L), wv = new Float64Array(L);
    var ee = 0, bx = 0, by = 0, bz = 0;
    for (k = 0; k < L; k++) {
      q = (i - wl + k) % N;
      var v = r.wv[q];
      tx[k] = r.gx[q] - v * r.ux[q]; ty[k] = r.gy[q] - v * r.uy[q]; tz[k] = r.gz[q] - v * r.uz[q];
      wv[k] = v; ee += v * v;
    }
    var gpsOk = !isFinite(yawL) || yawL < p.yawExcDeg;
    if (gpsOk && ee > 1e-6) {
      for (k = 0; k < L; k++) { bx += tx[k] * wv[k]; by += ty[k] * wv[k]; bz += tz[k] * wv[k]; }
      bx /= ee; by /= ee; bz /= ee;
      if (Math.sqrt(bx * bx + by * by + bz * bz) < this.tanLim) {
        for (k = 0; k < L; k++) { tx[k] -= wv[k] * bx; ty[k] -= wv[k] * by; tz[k] -= wv[k] * bz; }
      }
    }
    var sx = 0, sy = 0, sz = 0, excL = 0, excS = 0, ref = null;
    for (k = 0; k < L; k++) {
      sx += tx[k]; sy += ty[k]; sz += tz[k];
      var cx = sx * dt, cy = sy * dt, cz = sz * dt;
      var nrm = Math.sqrt(cx * cx + cy * cy + cz * cz);
      if (nrm > excL) excL = nrm;
      if (k === L - ws - 1) ref = [cx, cy, cz];
      if (k >= L - ws) {
        var ex = cx - ref[0], ey = cy - ref[1], ez = cz - ref[2];
        var ns = Math.sqrt(ex * ex + ey * ey + ez * ez);
        if (ns > excS) excS = ns;
      }
    }
    excL *= DEG; excS *= DEG;

    var joltMax = 0, tapV = 0, tapR = 0, tapN = 0;
    for (k = i - this.wj; k <= i; k++) joltMax = Math.max(joltMax, r.jolt[k % N]);
    var tiltOk = r.znl[i % N] > p.tapMinTilt;
    for (k = i - this.wt; k <= i; k++) {
      q = k % N;
      tapV = Math.max(tapV, r.tv[q]);
      tapR = Math.max(tapR, r.rock[q]);
      if (tiltOk) tapN = Math.max(tapN, r.tn[q]);
    }

    // background level of each tap signal (median of the previous decisions)
    var eps = 1e-3, relN = NaN, relV = NaN, relR = NaN;
    if (this.hn.length) {
      relN = tapN / (median(this.hn) + eps);
      relV = tapV / (median(this.hv) + eps);
      relR = tapR / (median(this.hr) + eps);
    }
    this.hn.push(tapN); this.hv.push(tapV); this.hr.push(tapR);
    if (this.hn.length > this.kb) { this.hn.shift(); this.hv.shift(); this.hr.shift(); }
    var calmV = relV < p.tapJoltRel;
    var tap = isFinite(relN) && calmV &&
      ((tapN > p.tapPeak && relN > p.tapRel) || (tapR > p.tapGyroPeak && relR > p.tapRel));

    var factor = joltMax > p.joltThr ? p.joltFactor : 1.0;
    var reason = 0;
    if (excS > p.excShortDeg * factor) reason |= 1;
    if (excL > p.excLongDeg * factor) reason |= 2;
    if (isFinite(yawS) && yawS > p.yawExcDeg) reason |= 4;
    if (tap) reason |= 8;
    // Memory: once a person has the phone, it stays "human" until the phone is put down:
    // still and back within restDeg of its pose before the pickup, or lying still elsewhere
    // for stillTime, or no human signal at all for maxQuiet.
    var restAngle = NaN, qi = i % N;
    if (reason > 0) {
      if (this.state === 0) {
        var qr = (i - ws) % N;
        this.rest = [r.ux[qr], r.uy[qr], r.uz[qr]];
      }
      this.state = 1; this.quiet = 0; this.very = 0;
    } else if (this.state) {
      this.quiet++;
      this.very = excL < p.stillDeg ? this.very + 1 : 0;
      var dot = r.ux[qi] * this.rest[0] + r.uy[qi] * this.rest[1] + r.uz[qi] * this.rest[2];
      restAngle = Math.acos(Math.max(-1, Math.min(1, dot))) * DEG;
      if (this.quiet >= this.kh && restAngle < p.restDeg) this.state = 0;
      else if (this.very >= this.ks) this.state = 0;
      else if (this.quiet >= this.kq) this.state = 0;
      else this.state = this.quiet >= this.kh ? 2 : 1;
    }
    var human = this.state > 0;

    return {
      t: i * dt, human: human, reason: reason, state: this.state,
      f: { restAngle: restAngle, excShort: excS, excLong: excL, jolt: joltMax, yawShort: yawS, yawLong: yawL,
           tapNormal: tapN, tapVertical: tapV, tapRock: tapR,
           tapNormalRel: relN, tapVerticalRel: relV, tapRockRel: relR,
           factor: factor, up: [r.ux[i % N], r.uy[i % N], r.uz[i % N]], yawSign: this.yawSign }
    };
  };

  var api = { Detector: Detector, DEFAULTS: DEFAULTS, REASONS: REASONS, STATES: STATES, butter2: butter2 };
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  else root.MotionDetector = api;
})(this);
