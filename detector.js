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
    restDeg: 10.0, stillDeg: 1.5, stillTime: 8.0, maxQuiet: 30.0, flatDeg: 15.0,
    // events: pick-up, put-down, tap, moved
    pickDeg: 25.0, liftM: 0.08, liftWin: 1.0, liftRef: 1.0, shiftM: 0.12, tapConfirm: 0.3, tapStillDeg: 3.0, calmWin: 0.5, calmDeg: 2.0,
    // direction of a move, and learning the car's forward direction from GPS speed changes
    dirPre: 0.5, dirRef: 0.5, dirAfter: 0.8,
    learnMinSpeed: 1.0, learnMinAcc: 0.3, learnGap: 1.5, learnW: 2.0, learnN: 5, learnConsist: 0.5,
    // gyroscope check against the accelerometer, and accelerometer-only mode
    accLpHz: 1.0, gbaseTau: 30.0, accMargin: 0.3, checkSpan: 2.0, checkCarDeg: 4.0, checkWin: 20.0,
    checkMin: 10.0, checkYawDeg: 5.0, checkTrust: 15.0, checkMotionDeg: 1.0,
    gyroBadDeg: 5.0, gyroGoodDeg: 3.0, gyroLatch: true, gyroStartTrusted: true,
    accTiltDeg: 24.0, accSlowDeg: 24.0, accJoltThr: 2.5, accStillDeg: 4.0,
    yawSign: 1,          // +1, -1, or 'auto' (learn the sign of GPS course vs gyro yaw from turns)
    initUp: null         // optional [x, y, z] start value of the gravity filter
  };

  var REASONS = { 1: 'tilt', 2: 'slow_tilt', 4: 'yaw', 8: 'tap', 16: 'tilt_acc', 32: 'slow_tilt_acc' };
  var GYRO_STATES = { 0: 'not yet verified', 1: 'trusted', 2: 'unreliable' };
  var STATES = { 0: 'car only', 1: 'human: moving', 2: 'human: holding' };
  var EVENTS = { 1: 'pick-up', 2: 'put-down', 3: 'tap', 4: 'moved' };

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
  /* Start a DC-gain-1 filter as if input x0 had always been there (no start-up transient). */
  Filter.prototype.settle = function (x0) {
    for (var k = 0; k < this.s.length; k++) {
      var c = this.s[k];
      this.z[k] = [(1 - c.b[0]) * x0, (c.b[2] - c.a2) * x0];
    }
  };
  function angleDeg(a0, a1, a2, b0, b1, b2) {
    return Math.acos(Math.max(-1, Math.min(1, a0 * b0 + a1 * b1 + a2 * b2))) * DEG;
  }
  /* Rotation matrix of a rotation vector; same arithmetic as _rodrigues in detector.py. */
  function rodrigues(wx, wy, wz) {
    var th = Math.sqrt(wx * wx + wy * wy + wz * wz);
    if (th < 1e-12) return [[1.0, -wz, wy], [wz, 1.0, -wx], [-wy, wx, 1.0]];
    var kx = wx / th, ky = wy / th, kz = wz / th, c = Math.cos(th), sn = Math.sin(th), C = 1 - c;
    return [[c + kx * kx * C, kx * ky * C - kz * sn, kx * kz * C + ky * sn],
            [ky * kx * C + kz * sn, c + ky * ky * C, ky * kz * C - kx * sn],
            [kz * kx * C - ky * sn, kz * ky * C + kx * sn, c + kz * kz * C]];
  }

  /* Displacement from sample s0 to i in the phone frame of s0, with a zero-velocity update (move_vector). */
  function moveVector(r, N, dt, s0, i, nref, noZupt) {
    var gx = 0, gy = 0, gz = 0, k, q;
    for (k = s0 - nref; k < s0; k++) { q = k % N; gx += r.rax[q]; gy += r.ray[q]; gz += r.raz[q]; }
    gx /= nref; gy /= nref; gz /= nref;
    var R = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    var vx = 0, vy = 0, vz = 0, dx = 0, dy = 0, dz = 0;
    for (k = s0; k <= i; k++) {
      q = k % N;
      var a0 = r.rax[q], a1 = r.ray[q], a2 = r.raz[q];
      var lx = R[0][0] * a0 + R[0][1] * a1 + R[0][2] * a2 - gx;
      var ly = R[1][0] * a0 + R[1][1] * a1 + R[1][2] * a2 - gy;
      var lz = R[2][0] * a0 + R[2][1] * a1 + R[2][2] * a2 - gz;
      vx += lx * dt; vy += ly * dt; vz += lz * dt;
      dx += vx * dt; dy += vy * dt; dz += vz * dt;
      var Q = rodrigues(r.rwx[q] * dt, r.rwy[q] * dt, r.rwz[q] * dt), M = [];
      for (var a = 0; a < 3; a++) {
        M.push([0, 1, 2].map(function (c) { return R[a][0] * Q[0][c] + R[a][1] * Q[1][c] + R[a][2] * Q[2][c]; }));
      }
      R = M;
    }
    if (noZupt) {        // lift: displacement along the measured gravity direction
      var gn = Math.sqrt(gx * gx + gy * gy + gz * gz);
      return (dx * gx + dy * gy + dz * gz) / gn;
    }
    var c = dt * (i + 1 - s0 + 1) / 2.0;
    return [dx - vx * c, dy - vy * c, dz - vz * c];
  }

  /* [forward, right, up] in phone terms and [forward, left, up] in car terms (move_axes in detector.py). */
  function moveAxes(d, u, fwdCar) {
    var ux = u[0], uy = u[1], uz = u[2];
    var ver = d[0] * ux + d[1] * uy + d[2] * uz;
    var hx = d[0] - ver * ux, hy = d[1] - ver * uy, hz = d[2] - ver * uz;
    var rx = 1.0 - ux * ux, ry = -ux * uy, rz = -ux * uz, fx, fy, fz;
    var nr = Math.sqrt(rx * rx + ry * ry + rz * rz);
    if (nr >= 0.3) {
      rx /= nr; ry /= nr; rz /= nr;
      fx = uy * rz - uz * ry; fy = uz * rx - ux * rz; fz = ux * ry - uy * rx;
    } else {
      fx = -uy * ux; fy = 1.0 - uy * uy; fz = -uy * uz;
      var nf = Math.sqrt(fx * fx + fy * fy + fz * fz);
      fx /= nf; fy /= nf; fz /= nf;
      rx = fy * uz - fz * uy; ry = fz * ux - fx * uz; rz = fx * uy - fy * ux;
    }
    var out = { phone: [hx * fx + hy * fy + hz * fz, hx * rx + hy * ry + hz * rz, ver], car: null };
    if (fwdCar) {
      var cx = fwdCar[0], cy = fwdCar[1], cz = fwdCar[2];
      var cv = cx * ux + cy * uy + cz * uz;
      cx -= cv * ux; cy -= cv * uy; cz -= cv * uz;
      var nc = Math.sqrt(cx * cx + cy * cy + cz * cz);
      if (nc > 1e-6) {
        cx /= nc; cy /= nc; cz /= nc;
        var lx = uy * cz - uz * cy, ly = uz * cx - ux * cz, lz = ux * cy - uy * cx;
        out.car = [hx * cx + hy * cy + hz * cz, hx * lx + hy * ly + hz * lz, ver];
      }
    }
    return out;
  }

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
    this.wc = Math.min(Math.trunc(p.checkSpan * fs), this.wl);
    this.kc = Math.round(p.checkWin / p.hop);
    this.kmin = Math.round(p.checkMin / p.hop);
    this.ktrust = Math.round(p.checkTrust / p.hop);
    // gyroscope state: 0 not yet verified, 1 trusted, 2 unreliable
    this.gstate = p.gyroStartTrusted ? 1 : 0; this.recent = []; this.nvalid = 0; this.prevOk = null;
    this.restA = null;
    this.hop = Math.max(1, Math.trunc(p.hop * fs));
    this.kb = Math.trunc(p.tapBaseWin / p.hop);
    this.kh = Math.max(1, Math.round(p.hold / p.hop));
    this.ks = Math.max(1, Math.round(p.stillTime / p.hop));
    this.kq = Math.max(1, Math.round(Math.min(p.maxQuiet, 1e6) / p.hop));
    // memory state: 0 car only, 1 human moving, 2 human holding
    this.state = 0; this.quiet = 0; this.very = 0; this.rest = null;
    this.kt = Math.max(1, Math.round(p.tapConfirm / p.hop));
    this.wc5 = Math.max(1, Math.round(p.calmWin * fs));
    this.picked = false; this.moved = false; this.tapAt = -1; this.tapUp = null; this.calm = 0; this.settle = 0;
    this.prevReason = 0;
    this.lgap = Math.round(p.learnGap * fs);
    this.npre = Math.round(p.dirPre * fs); this.nref = Math.round(p.dirRef * fs);
    this.kdir = Math.max(1, Math.round(p.dirAfter / p.hop));
    this.lpend = []; this.lprev = null; this.clean = false;
    this.ls = [0, 0, 0]; this.lw = 0; this.ln = 0;
    this.epI = 0; this.dirAt = -1; this.epJ = 0; this.epBits = 0;
    this.klift = Math.max(1, Math.round(p.liftWin / p.hop)); this.nlref = Math.round(p.liftRef * fs);
    this.tanLim = Math.tan(p.yawAxisDeg / DEG);
    var N = this.N = this.wl + this.dly + 2;
    var names = ['gx', 'gy', 'gz', 'ux', 'uy', 'uz', 'wv', 'jolt', 'tn', 'tv', 'rock', 'psi', 'znl',
                 'ax_', 'ay_', 'az_', 'thc', 'thg', 'ja', 'clx', 'cly', 'clz', 'rax', 'ray', 'raz', 'rwx', 'rwy', 'rwz'];
    this.r = {};
    for (var n = 0; n < names.length; n++) this.r[names[n]] = new Float64Array(N);

    this.hp = new Filter([butter2('high', 0.5, fs)]);
    var hiTap = Math.min(25.0, 0.45 * fs), hiRock = Math.min(15.0, 0.45 * fs);
    this.fa = [band(3.0, hiTap, fs), band(3.0, hiTap, fs), band(3.0, hiTap, fs)];
    this.fr = [band(3.0, hiRock, fs), band(3.0, hiRock, fs), band(3.0, hiRock, fs)];
    var lp = function () { return new Filter([butter2('low', p.accLpHz, fs)]); };
    this.fl = [lp(), lp(), lp()];          // accelerometer gravity direction
    this.fc = [lp(), lp(), lp()];          // integrated gyroscope, filtered the same way
    this.hpa = new Filter([butter2('high', 0.5, fs)]);
    this.gsum = [0, 0, 0];
    this.gbase = null; this.gbz = 0;
    this.gref = null;      // the phone's own "1 g" level for the gravity filter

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
    r.rax[q] = ax; r.ray[q] = ay; r.raz[q] = az; r.rwx[q] = wx; r.rwy[q] = wy; r.rwz[q] = wz;
    // gravity filter: rotate with the gyro, correct slowly from the accelerometer when calm
    var cx = wy * g[2] - wz * g[1], cy = wz * g[0] - wx * g[2], cz = wx * g[1] - wy * g[0];
    g[0] -= cx * dt; g[1] -= cy * dt; g[2] -= cz * dt;
    var an = Math.sqrt(ax * ax + ay * ay + az * az), wn = Math.sqrt(wx * wx + wy * wy + wz * wz);
    this.gref = this.gref === null ? an : this.gref + (dt / p.gbaseTau) * (an - this.gref);
    if (Math.abs(an - this.gref) < p.gateAcc && wn < p.gateRate) {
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

    // accelerometer gravity direction and the tilt that car acceleration can fake
    if (i === 0) { this.fl[0].settle(ax); this.fl[1].settle(ay); this.fl[2].settle(az); }
    var lx = this.fl[0].step(ax), ly = this.fl[1].step(ay), lz = this.fl[2].step(az);
    var amag = Math.max(Math.sqrt(lx * lx + ly * ly + lz * lz), 1e-6);
    var alpha = dt / p.gbaseTau;
    if (this.gbase === null) this.gbz = (1.0 - alpha) * amag;
    var gb = alpha * amag + this.gbz;      // exponential average, like scipy.signal.lfilter
    this.gbz = (1.0 - alpha) * gb;
    this.gbase = gb;
    var excess = Math.max(amag - gb - p.accMargin, 0.0);
    r.thc[q] = Math.acos(Math.max(-1, Math.min(1, gb / (gb + excess)))) * DEG;
    r.thg[q] = Math.acos(Math.max(-1, Math.min(1, gb / amag))) * DEG;
    r.ax_[q] = lx / amag; r.ay_[q] = ly / amag; r.az_[q] = lz / amag;
    r.ja[q] = Math.abs(this.hpa.step(Math.sqrt(ax * ax + ay * ay + az * az)));
    this.gsum[0] += wx; this.gsum[1] += wy; this.gsum[2] += wz;
    r.clx[q] = this.fc[0].step(this.gsum[0] * dt);
    r.cly[q] = this.fc[1].step(this.gsum[1] * dt);
    r.clz[q] = this.fc[2].step(this.gsum[2] * dt);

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
    this.lpend.push([Math.round(t * this.fs), speed]);     // for learning the car's forward direction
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

    // accelerometer tilt: change of gravity direction minus what car acceleration explains
    var qn = i % N, q2 = (i - ws) % N, q6 = (i - wl) % N, qc = (i - this.wc) % N;
    var accS = Math.max(angleDeg(r.ax_[qn], r.ay_[qn], r.az_[qn], r.ax_[q2], r.ay_[q2], r.az_[q2]) - r.thc[qn] - r.thc[q2], 0.0);
    var accL = Math.max(angleDeg(r.ax_[qn], r.ay_[qn], r.az_[qn], r.ax_[q6], r.ay_[q6], r.az_[q6]) - r.thc[qn] - r.thc[q6], 0.0);
    var joltA = 0;
    for (k = i - this.wj; k <= i; k++) joltA = Math.max(joltA, r.ja[k % N]);
    // cross-check: rotate the gravity direction of checkSpan ago by what the gyroscope measured
    var chkErr = NaN;
    if (r.thg[qn] < p.checkCarDeg && r.thg[qc] < p.checkCarDeg) {
      var ox = -(r.clx[qn] - r.clx[qc]), oy = -(r.cly[qn] - r.cly[qc]), oz = -(r.clz[qn] - r.clz[qc]);
      var vx = r.ax_[qc], vy = r.ay_[qc], vz = r.az_[qc];
      var phi = Math.sqrt(ox * ox + oy * oy + oz * oz), px = vx, py = vy, pz = vz;
      if (phi >= 1e-12) {                  // Rodrigues rotation
        var kx = ox / phi, ky = oy / phi, kz = oz / phi, c = Math.cos(phi), sn = Math.sin(phi);
        var kv = kx * vx + ky * vy + kz * vz;
        px = vx * c + (ky * vz - kz * vy) * sn + kx * kv * (1 - c);
        py = vy * c + (kz * vx - kx * vz) * sn + ky * kv * (1 - c);
        pz = vz * c + (kx * vy - ky * vx) * sn + kz * kv * (1 - c);
      }
      var seen = Math.max(angleDeg(px, py, pz, vx, vy, vz),
                          angleDeg(r.ax_[qn], r.ay_[qn], r.az_[qn], vx, vy, vz));
      var turning = Math.abs(-(ox * r.ax_[qn] + oy * r.ay_[qn] + oz * r.az_[qn]) * DEG) > p.checkYawDeg;
      var calm = accS < p.accTiltDeg && joltA < p.accJoltThr && !turning;
      if (seen >= p.checkMotionDeg && calm) chkErr = angleDeg(px, py, pz, r.ax_[qn], r.ay_[qn], r.az_[qn]);
    }
    if (isFinite(chkErr)) {
      this.nvalid++;
      this.recent.push(chkErr);
      if (this.recent.length > this.kc) this.recent.shift();
      if (this.recent.length >= this.kmin) {
        var med = median(this.recent);
        if (this.gstate !== 2 && med > p.gyroBadDeg) this.gstate = 2;
        else if (this.gstate === 2 && !p.gyroLatch && med < p.gyroGoodDeg) this.gstate = 1;
        else if (this.gstate === 0 && this.nvalid >= this.ktrust && med < p.gyroGoodDeg) this.gstate = 1;
      }
    }
    var gyroOk = this.gstate === 1;

    var factor = joltMax > p.joltThr ? p.joltFactor : 1.0;
    var factorA = joltA > p.accJoltThr ? p.joltFactor : 1.0;
    var reason = 0;
    if (gyroOk) {
      if (excS > p.excShortDeg * factor) reason |= 1;
      if (excL > p.excLongDeg * factor) reason |= 2;
      if (isFinite(yawS) && yawS > p.yawExcDeg) reason |= 4;
      if (tap) reason |= 8;
    } else {
      if (accS > p.accTiltDeg * factorA) reason |= 16;
      if (accL > p.accSlowDeg * factorA) reason |= 32;
    }
    // Memory: once a person has the phone, it stays "human" until the phone is put down:
    // calm and back within restDeg of its pose before the pickup, or lying still elsewhere
    // for stillTime, or no human signal at all for maxQuiet. Mirrors the loop in detector.py.
    var restAngle = NaN, qi = i % N, qp = (i - this.wc5) % N;
    if (this.prevOk !== null && gyroOk !== this.prevOk) {
      this.state = 0; this.quiet = 0; this.very = 0;   // measuring mode changed: start the memory again
      this.picked = false; this.moved = false; this.tapAt = -1; this.settle = 0; this.rest = null;
      this.ls = [0, 0, 0]; this.lw = 0; this.ln = 0; this.dirAt = -1;
    }
    // learn the car's forward direction: horizontal force vs GPS speed change
    while (this.lpend.length && this.lpend[0][0] <= i) {
      var fix = this.lpend.shift(), gk = fix[0], vk = fix[1];
      if (this.lprev !== null && this.clean && gyroOk) {
        var gk0 = this.lprev[0], v0 = this.lprev[1];
        if (gk - gk0 > 0 && gk - gk0 <= this.lgap && gk0 + 1 > i - N && isFinite(vk) && isFinite(v0) &&
            Math.min(vk, v0) >= p.learnMinSpeed) {
          var aG = (vk - v0) / ((gk - gk0) / this.fs);
          if (Math.abs(aG) >= p.learnMinAcc) {
            var sfx = 0, sfy = 0, sfz = 0, cnt = gk - gk0;
            for (var qq = gk0 + 1; qq <= gk; qq++) { var q3 = qq % N; sfx += r.rax[q3]; sfy += r.ray[q3]; sfz += r.raz[q3]; }
            sfx /= cnt; sfy /= cnt; sfz /= cnt;
            var qg = gk % N, u0 = r.ux[qg], u1 = r.uy[qg], u2 = r.uz[qg];
            var fv = sfx * u0 + sfy * u1 + sfz * u2;
            this.ls[0] += aG * (sfx - fv * u0); this.ls[1] += aG * (sfy - fv * u1); this.ls[2] += aG * (sfz - fv * u2);
            this.lw += aG * aG; this.ln++;
          }
        }
      }
      this.lprev = [gk, vk]; this.clean = true;
    }
    this.prevOk = gyroOk;
    var was = this.state, tiltBits = gyroOk ? 3 : 48;
    var calmAng = gyroOk ? angleDeg(r.ux[qi], r.uy[qi], r.uz[qi], r.ux[qp], r.uy[qp], r.uz[qp])
                         : angleDeg(r.ax_[qi], r.ay_[qi], r.az_[qi], r.ax_[qp], r.ay_[qp], r.az_[qp]);
    this.calm = calmAng < p.calmDeg ? this.calm + 1 : 0;
    var self = this;
    function restAng() {
      if (self.rest === null) return NaN;
      if (gyroOk) return angleDeg(r.ux[qi], r.uy[qi], r.uz[qi], self.rest[0], self.rest[1], self.rest[2]);
      return Math.max(angleDeg(r.ax_[qi], r.ay_[qi], r.az_[qi], self.restA[0], self.restA[1], self.restA[2]) - r.thc[qi], 0.0);
    }
    var ang = restAng();
    var back = ang < p.restDeg && this.calm >= this.kh && !(reason & ~tiltBits);
    var active = reason > 0;
    if (this.settle) {
      // just put down: the tilt windows still hold the put-down motion; ignore them while calm in place
      this.settle--;
      if (!(reason & tiltBits)) this.settle = 0;
      else if (ang < p.restDeg && this.calm && !(reason & ~tiltBits)) active = false;
    }
    if (this.state && this.picked && back) {
      this.state = 0; this.settle = this.ks;           // put back in its place
    } else if (active) {
      if (this.state === 0) {
        var qr = (i - ws) % N;
        this.rest = [r.ux[qr], r.uy[qr], r.uz[qr]];
        this.restA = [r.ax_[qr], r.ay_[qr], r.az_[qr]];
        this.picked = false; this.moved = false;
        this.epI = i; this.epJ = j; this.dirAt = j + this.kdir; this.epBits = 0;
        ang = restAng();
      }
      this.state = 1; this.quiet = 0; this.very = 0;
    } else if (this.state) {
      this.quiet++;
      var cosFlat = Math.cos(p.flatDeg / DEG);
      if (gyroOk) this.very = (excL < p.stillDeg && Math.abs(r.uz[qi]) > cosFlat) ? this.very + 1 : 0;
      else this.very = (accL < p.accStillDeg && Math.abs(r.az_[qi]) > cosFlat) ? this.very + 1 : 0;
      if (this.quiet >= this.kh && ang < p.restDeg) this.state = 0;
      else if (this.very >= this.ks) { this.state = 0; this.ls = [0, 0, 0]; this.lw = 0; this.ln = 0; }
      else if (this.quiet >= this.kq) { this.state = 0; this.ls = [0, 0, 0]; this.lw = 0; this.ln = 0; }
      else this.state = this.quiet >= this.kh ? 2 : 1;
    }
    if (this.state) restAngle = ang;
    if (this.state || !gyroOk) this.clean = false;
    // direction of the move, from the hand's acceleration
    var move = null, shifted = false;
    if (this.state) this.epBits |= reason;
    if (j === this.dirAt) {
      var s0 = this.epI - this.npre, dv = null;
      if (this.state && gyroOk) {
        dv = moveVector(r, N, this.dt, s0, i, this.nref, false);
        // taps alone do not count: a tap episode has no tilt or turn signal
        shifted = !!(this.epBits & 7) && Math.sqrt(dv[0] * dv[0] + dv[1] * dv[1] + dv[2] * dv[2]) >= p.shiftM;
      }
      if (this.state && gyroOk && (this.picked || ang >= p.restDeg || shifted)) {
        var ln_ = Math.sqrt(this.ls[0] * this.ls[0] + this.ls[1] * this.ls[1] + this.ls[2] * this.ls[2]);
        var learned = this.ln >= p.learnN && this.lw >= p.learnW && ln_ >= p.learnConsist * this.lw;
        var q0 = s0 % N;
        move = moveAxes(dv, [r.ux[q0], r.uy[q0], r.uz[q0]],
                        learned ? [this.ls[0] / ln_, this.ls[1] / ln_, this.ls[2] / ln_] : null);
      }
      this.dirAt = -1;
    }
    // events: 1 pick-up, 2 put-down, 3 tap, 4 moved (turned in its place, no pick-up)
    var ev = 0;
    if (reason & 7) this.tapAt = -1;                   // a tilt or turn follows: not a plain tap
    else if ((reason & 8) && !(this.prevReason & 8)) {
      this.tapAt = j + this.kt; this.tapUp = [r.ux[qi], r.uy[qi], r.uz[qi]];
    }
    this.prevReason = reason;
    var lifted = false;
    if (this.state && gyroOk && !this.picked && j - this.epJ <= this.klift && (this.epBits & 7)) {
      lifted = moveVector(r, N, this.dt, this.epI - this.npre, i, this.nlref, true) >= p.liftM;
    }
    if (this.state && !this.picked && (ang >= p.pickDeg || lifted || shifted)) {
      this.picked = true; ev = 1;
    } else if (was && this.state === 0) {
      if (this.picked) ev = 2;
      this.picked = false; this.moved = false; this.tapAt = -1;
    } else if (this.state && !this.picked && !this.moved && this.calm >= this.kh && ang >= p.restDeg) {
      this.moved = true; ev = 4;
      this.ls = [0, 0, 0]; this.lw = 0; this.ln = 0;          // new pose in the car: learn forward again
    } else if (j === this.tapAt) {
      var tu = this.tapUp;
      if (r.ux[qi] * tu[0] + r.uy[qi] * tu[1] + r.uz[qi] * tu[2] > Math.cos(p.tapStillDeg / DEG)) ev = 3;
      this.tapAt = -1;
    }
    var human = this.state > 0;

    return {
      t: i * dt, human: human, reason: reason, state: this.state, gyroState: this.gstate, event: ev, move: move,
      carDir: { n: this.ln, ok: this.ln >= p.learnN && this.lw >= p.learnW &&
        Math.sqrt(this.ls[0] * this.ls[0] + this.ls[1] * this.ls[1] + this.ls[2] * this.ls[2]) >= p.learnConsist * this.lw },
      f: { checkErr: chkErr, accShort: accS, accLong: accL, joltAcc: joltA, factorA: factorA, thetaCar: r.thc[qn],
           restAngle: restAngle, excShort: excS, excLong: excL, jolt: joltMax, yawShort: yawS, yawLong: yawL,
           tapNormal: tapN, tapVertical: tapV, tapRock: tapR,
           tapNormalRel: relN, tapVerticalRel: relV, tapRockRel: relR,
           factor: factor, up: [r.ux[i % N], r.uy[i % N], r.uz[i % N]], yawSign: this.yawSign }
    };
  };

  var api = { Detector: Detector, DEFAULTS: DEFAULTS, REASONS: REASONS, STATES: STATES, GYRO_STATES: GYRO_STATES,
              EVENTS: EVENTS,
              butter2: butter2 };
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  else root.MotionDetector = api;
})(this);
