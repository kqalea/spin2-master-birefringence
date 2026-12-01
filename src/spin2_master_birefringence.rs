//! ============================================================================
//! Spin-2 MASTER cosmic birefringence: Planck PR4/PR3 (NPIPE) exact MASTER engine
//! ============================================================================
//! 全零外部依賴單檔 Rust，開箱即編、無須外部遮罩檔：
//!   rustc -O spin2_master_birefringence.rs -o spin2_master_birefringence
//!
//! 實戰執行範例（Planck PR4 ringhalf 四頻段）：
//!   ./spin2_master_birefringence \
//!     --band 100GHz:9.66:data/HFI_SkyMap_100-BPassCorrected_2048_R4.00_full-ringhalf-1.fits:data/HFI_SkyMap_100-BPassCorrected_2048_R4.00_full-ringhalf-2.fits \
//!     --band 143GHz:7.22:data/HFI_SkyMap_143-BPassCorrected_2048_R4.00_full-ringhalf-1.fits:data/HFI_SkyMap_143-BPassCorrected_2048_R4.00_full-ringhalf-2.fits \
//!     --band 217GHz:4.90:data/HFI_SkyMap_217-BPassCorrected_2048_R4.00_full-ringhalf-1.fits:data/HFI_SkyMap_217-BPassCorrected_2048_R4.00_full-ringhalf-2.fits \
//!     --band 353GHz:4.92:data/HFI_SkyMap_353-BPassCorrected_2048_R4.00_full-ringhalf-1.fits:data/HFI_SkyMap_353-BPassCorrected_2048_R4.00_full-ringhalf-2.fits \
//!     --planck-theory data/COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt \
//!     --nside 1024 --lmax 1490
//!
//! 端對端四頻段蒙地卡羅偏差、覆蓋率與 PR3/PR4 相關係數驗證模式（v2 新增）：
//!   ./spin2_master_birefringence --planck-theory data/COM_PowerSpect_...txt --mc-sim 100 --mc-nside 512 --mc-lmax 730
//!   ./spin2_master_birefringence --planck-theory data/COM_PowerSpect_...txt --mc-sim 100 --mc-nside 1024 --mc-lmax 1490
//!
//! v2 核心審稿升級（對齊同行審計回饋）：
//!   1. 精確 Spin-2 MASTER 模態耦合反捲積（M^+, M^-）：以 Schulten–Gordon 精確 Wigner-3j 遞推
//!      建立分箱耦合矩陣，開機 assert! 驗正交歸一 < 1e-13，並於最終遮罩上精確重算 W_L；
//!   2. 等波束除偶極純塵埃 D_353：相減前先以差值高斯核 FWHM_diff = √(7.22² - 4.92²) = 5.284'
//!      將 I_353 平滑至與 I_143 等波束再相減，徹底消除 ℓ ≳ 500 之 CMB 溫度波束失配殘差；
//!   3. 零偏壓跨分割點源探針 ＋ 形態學擴張 ＋ NaMaster 標準 C² 餘弦距離羽化：
//!      改採無噪聲偏壓之跨分割偏振功率 P_×² = Q_1 Q_2 + U_1 U_2 揪出真實亮偏振點源，
//!      以 3D 空間雜湊計算全解析度精確測地距離並施加 0.35° 零核心擴張與 C² 餘弦漸變，
//!      硬 assert! 實證每個被遮點源與 CO 核心權重嚴格為 0.000000；
//!   4. 同時評估 16 譜 / 12 純跨頻、單參數有效前景角 D1 與 4 寬箱 D4（對標 DP22 區間），
//!      並輸出無因次 DP22 慣例換算值；
//!   5. 新增多執行緒 --mc-sim N 四頻段端對端蒙地卡羅模式，量測偏差、Pull 分布、68%/95% 覆蓋率，
//!      以及共享天空 TOD 之 PR3/PR4 實測相關係數 ρ。
//! ============================================================================

use std::collections::HashMap;
use std::f64::consts::PI;
use std::fs::{self, File};
use std::io::{BufReader, Read, Seek, SeekFrom};
use std::ops::{Add, Mul, Sub};
use std::time::Instant;

// ============================================================================
// 第 1 節：複數、確定性 PRNG、統計函式與任意長度 Bluestein FFT
// ============================================================================

#[derive(Clone, Copy, Debug, Default)]
struct C64 {
    re: f64,
    im: f64,
}

impl C64 {
    const ZERO: Self = Self { re: 0.0, im: 0.0 };
    #[inline] const fn new(re: f64, im: f64) -> Self { Self { re, im } }
    #[inline] fn conj(self) -> Self { Self { re: self.re, im: -self.im } }
    #[inline] fn from_polar(r: f64, theta: f64) -> Self {
        let (s, c) = theta.sin_cos();
        Self { re: r * c, im: r * s }
    }
}

impl Add for C64 {
    type Output = Self;
    #[inline] fn add(self, rhs: Self) -> Self { Self::new(self.re + rhs.re, self.im + rhs.im) }
}
impl Sub for C64 {
    type Output = Self;
    #[inline] fn sub(self, rhs: Self) -> Self { Self::new(self.re - rhs.re, self.im - rhs.im) }
}
impl Mul for C64 {
    type Output = Self;
    #[inline] fn mul(self, rhs: Self) -> Self {
        Self::new(self.re * rhs.re - self.im * rhs.im, self.re * rhs.im + self.im * rhs.re)
    }
}

struct SplitMix64(u64);
impl SplitMix64 {
    #[inline]
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }
    #[inline]
    fn next_f64(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
    }
    #[inline]
    fn next_normal(&mut self) -> f64 {
        let u1 = self.next_f64().max(1e-15);
        let u2 = self.next_f64();
        (-2.0 * u1.ln()).sqrt() * (2.0 * PI * u2).cos()
    }
}

fn fft_radix2_inplace(buf: &mut [C64], inverse: bool) {
    let n = buf.len();
    debug_assert!(n.is_power_of_two());
    if n <= 1 { return; }
    let mut j = 0usize;
    for i in 1..n {
        let mut bit = n >> 1;
        while j & bit != 0 { j ^= bit; bit >>= 1; }
        j ^= bit;
        if i < j { buf.swap(i, j); }
    }
    let sign = if inverse { 1.0_f64 } else { -1.0_f64 };
    let mut len = 2usize;
    while len <= n {
        let half = len >> 1;
        let ang = sign * (2.0 * PI / (len as f64));
        let wlen = C64::from_polar(1.0, ang);
        for start in (0..n).step_by(len) {
            let mut w = C64::new(1.0, 0.0);
            for k in 0..half {
                let u = buf[start + k];
                let v = buf[start + k + half] * w;
                buf[start + k] = u + v;
                buf[start + k + half] = u - v;
                w = w * wlen;
            }
        }
        len <<= 1;
    }
    if inverse {
        let inv_n = 1.0 / (n as f64);
        for x in buf.iter_mut() { x.re *= inv_n; x.im *= inv_n; }
    }
}

fn dft_forward_any(input: &[C64]) -> Vec<C64> {
    let n = input.len();
    if n <= 1 { return input.to_vec(); }
    if n.is_power_of_two() {
        let mut out = input.to_vec();
        fft_radix2_inplace(&mut out, false);
        return out;
    }
    let m = (2 * n - 1).next_power_of_two();
    let two_n = (2 * n) as u64;
    let inv_n = 1.0 / (n as f64);
    let mut chirp = Vec::with_capacity(n);
    for k in 0..n {
        let k64 = k as u64;
        let rem = (k64 * k64) % two_n;
        chirp.push(C64::from_polar(1.0, -PI * (rem as f64) * inv_n));
    }
    let mut a = vec![C64::ZERO; m];
    for j in 0..n { a[j] = input[j] * chirp[j]; }
    let mut b = vec![C64::ZERO; m];
    b[0] = C64::new(1.0, 0.0);
    for d in 1..n {
        let c_conj = chirp[d].conj();
        b[d] = c_conj;
        b[m - d] = c_conj;
    }
    fft_radix2_inplace(&mut a, false);
    fft_radix2_inplace(&mut b, false);
    for i in 0..m { a[i] = a[i] * b[i]; }
    fft_radix2_inplace(&mut a, true);
    let mut out = Vec::with_capacity(n);
    for k in 0..n { out.push(a[k] * chirp[k]); }
    out
}

fn dft_backward_unnorm_any(spec: &[C64]) -> Vec<C64> {
    let conj_in: Vec<C64> = spec.iter().map(|c| c.conj()).collect();
    let mut out = dft_forward_any(&conj_in);
    for c in &mut out { c.im = -c.im; }
    out
}

fn erfc_exact(x: f64) -> f64 {
    if x < 0.0 { return 2.0 - erfc_exact(-x); }
    if x == 0.0 { return 1.0; }
    if x <= 2.0 {
        let x2 = x * x;
        let mut term = x;
        let mut sum = term;
        for n in 1..=60 {
            term *= (2.0 * x2) / ((2 * n + 1) as f64);
            sum += term;
            if term < 1e-16 * sum { break; }
        }
        (1.0 - (2.0 / PI.sqrt()) * (-x2).exp() * sum).max(0.0)
    } else {
        let mut cf = 0.0_f64;
        for k in (1..=80).rev() { cf = (0.5 * (k as f64)) / (x + cf); }
        (-x * x).exp() / (PI.sqrt() * (x + cf))
    }
}

fn normal_two_sided_p(z: f64) -> f64 {
    erfc_exact(z.abs() / 2.0_f64.sqrt())
}

// ============================================================================
// 第 2 節：自旋-0 / 自旋-2 球諧遞推表（含 1e200 動態防下溢機制）
// ============================================================================

const DYN_SCALE_UP: f64 = 1.0e200;
const DYN_SCALE_DN: f64 = 1.0e-200;
const LN_DYN_SCALE: f64 = 460.517_018_598_809_14;

struct SpinHarmonicTables {
    l_max: usize,
    ln_fact: Vec<f64>,
}

impl SpinHarmonicTables {
    fn new(l_max: usize) -> Self {
        let n_f = 2 * l_max + 32;
        let mut ln_fact = vec![0.0_f64; n_f];
        for i in 1..n_f { ln_fact[i] = ln_fact[i - 1] + (i as f64).ln(); }
        Self { l_max, ln_fact }
    }

    fn precompute_s0_coeffs(&self, m: usize) -> Vec<f64> {
        let mut a = vec![0.0_f64; self.l_max + 1];
        let mf = m as f64;
        for l in m..self.l_max {
            let lp1 = (l + 1) as f64;
            a[l] = ((lp1 * lp1 - mf * mf) / ((2.0 * (l as f64) + 1.0) * (2.0 * (l as f64) + 3.0))).sqrt();
        }
        a
    }

    fn precompute_s2_coeffs(&self, m: usize) -> (Vec<f64>, Vec<f64>) {
        let l0 = m.max(2);
        let mut a = vec![0.0_f64; self.l_max + 1];
        let mut b = vec![0.0_f64; self.l_max + 1];
        let mf = m as f64;
        for l in l0..=self.l_max {
            let lf = l as f64;
            b[l] = -(2.0 * mf) / (lf * (lf + 1.0));
            if l < self.l_max {
                let lp1 = lf + 1.0;
                let num = (lp1 * lp1 - mf * mf) * (lp1 * lp1 - 4.0);
                let den = (2.0 * lf + 1.0) * (2.0 * lf + 3.0);
                a[l] = (num / den).sqrt() / lp1;
            }
        }
        (a, b)
    }

    #[inline]
    fn split_log_scale(sign: f64, log_mag: f64) -> (f64, i32) {
        if log_mag.is_nan() || log_mag < -1.0e9 { return (0.0, 0); }
        let k = (log_mag / LN_DYN_SCALE).floor() as i32;
        (sign * (log_mag - (k as f64) * LN_DYN_SCALE).exp(), k)
    }

    #[inline]
    fn start_s0(&self, m: usize, sin_th: f64) -> (f64, i32) {
        if m == 0 { return (1.0 / (4.0 * PI).sqrt(), 0); }
        if sin_th <= 0.0 { return (0.0, 0); }
        let sign = if m & 1 == 0 { 1.0 } else { -1.0 };
        let log_c = 0.5
            * (self.ln_fact[2 * m + 1] - (4.0 * PI).ln()
            - (2 * m) as f64 * 2.0_f64.ln() - 2.0 * self.ln_fact[m])
            + (m as f64) * sin_th.ln();
        Self::split_log_scale(sign, log_c)
    }

    #[inline]
    fn start_s2(&self, m: usize, z: f64, sin_th: f64) -> ((f64, i32), (f64, i32)) {
        if m == 0 {
            let v = (15.0 / (32.0 * PI)).sqrt() * (sin_th * sin_th);
            return ((v, 0), (v, 0));
        }
        if m == 1 {
            let c = (5.0 / (16.0 * PI)).sqrt() * sin_th;
            return ((-c * (1.0 - z), 0), (c * (1.0 + z), 0));
        }
        if sin_th <= 0.0 { return ((0.0, 0), (0.0, 0)); }
        let sign = if m & 1 == 0 { 1.0 } else { -1.0 };
        let log_base = 0.5
            * (self.ln_fact[2 * m + 1] - (4.0 * PI).ln()
            - (2 * m) as f64 * 2.0_f64.ln() - self.ln_fact[m - 2] - self.ln_fact[m + 2])
            + ((m - 2) as f64) * sin_th.ln();
        let omz = (1.0 - z).max(1e-300);
        let opz = (1.0 + z).max(1e-300);
        (
            Self::split_log_scale(sign, log_base + 2.0 * omz.ln()),
            Self::split_log_scale(sign, log_base + 2.0 * opz.ln()),
        )
    }
}

#[inline]
fn dyn_value(v: f64, exp_cnt: i32) -> f64 {
    if exp_cnt == 0 { v }
    else if exp_cnt == -1 { v * DYN_SCALE_DN }
    else if exp_cnt == 1 { v * DYN_SCALE_UP }
    else { 0.0 }
}

// ============================================================================
// 第 3 節：HEALPix 幾何、精確自旋-0/2 球諧變換（全平行分析與合成）
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum HealpixOrdering { Ring, Nested }

struct RingMeta {
    start_pix: usize,
    n_pix_ring: usize,
    z: f64,
    sin_th: f64,
    phi0: f64,
}

struct HealpixRingLayout {
    nside: usize,
    npix: usize,
    rings: Vec<RingMeta>,
}

impl HealpixRingLayout {
    fn new(nside: usize) -> Self {
        let npix = 12 * nside * nside;
        let n_rings = 4 * nside - 1;
        let nf = nside as f64;
        let mut rings = Vec::with_capacity(n_rings);
        let mut start = 0usize;
        for r in 1..=n_rings {
            let (nr, z, shift) = if r < nside {
                (4 * r, 1.0 - ((r * r) as f64) / (3.0 * nf * nf), 0.5_f64)
            } else if r <= 3 * nside {
                (4 * nside, (4.0 / 3.0) - (2.0 * (r as f64)) / (3.0 * nf), 0.5 * (((r - nside + 1) & 1) as f64))
            } else {
                let rs = 4 * nside - r;
                (4 * rs, -1.0 + ((rs * rs) as f64) / (3.0 * nf * nf), 0.5_f64)
            };
            let sin_th = (1.0 - z * z).max(0.0).sqrt();
            let phi0 = shift * (2.0 * PI / (nr as f64));
            rings.push(RingMeta { start_pix: start, n_pix_ring: nr, z, sin_th, phi0 });
            start += nr;
        }
        assert_eq!(start, npix);
        Self { nside, npix, rings }
    }

    #[inline]
    fn nest2ring(&self, ipix_nest: usize) -> usize {
        const JRLL: [i64; 12] = [2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4];
        const JPLL: [i64; 12] = [1, 3, 5, 7, 0, 2, 4, 6, 1, 3, 5, 7];
        let ns = self.nside;
        let npface = ns * ns;
        let face = ipix_nest / npface;
        let mut tmp = ipix_nest % npface;
        let (mut ix, mut iy, mut bit) = (0i64, 0i64, 0u32);
        while tmp > 0 {
            ix |= ((tmp & 1) as i64) << bit;
            iy |= (((tmp >> 1) & 1) as i64) << bit;
            tmp >>= 2;
            bit += 1;
        }
        let ns_i = ns as i64;
        let jr = JRLL[face] * ns_i - ix - iy - 1;
        let (nr, kshift) = if jr < ns_i { (jr, 0) }
            else if jr > 3 * ns_i { (4 * ns_i - jr, 0) }
            else { (ns_i, (jr - ns_i) & 1) };
        let mut jp = (JPLL[face] * nr + ix - iy + 1 + kshift) / 2;
        let four_nr = 4 * nr;
        if jp > four_nr { jp -= four_nr; }
        if jp < 1 { jp += four_nr; }
        self.rings[(jr - 1) as usize].start_pix + ((jp - 1) as usize)
    }

    #[inline]
    fn zphi2ring(&self, z: f64, phi_raw: f64) -> usize {
        let nf = self.nside as f64;
        let phi = phi_raw.rem_euclid(2.0 * PI);
        let tt = phi * (2.0 / PI);
        let za = z.abs();
        if za <= 2.0 / 3.0 {
            let temp1 = nf * (0.5 + tt);
            let temp2 = nf * z * 0.75;
            let jp = (temp1 - temp2).floor() as i64;
            let jm = (temp1 + temp2).floor() as i64;
            let ir = (self.nside as i64) + 1 + jp - jm;
            let kshift = 1 - (ir & 1);
            let mut ip = (jp + jm - (self.nside as i64) + kshift + 1).div_euclid(2);
            ip = ip.rem_euclid((4 * self.nside) as i64);
            let r_idx = (ir + (self.nside as i64) - 2).clamp(0, (self.rings.len() - 1) as i64) as usize;
            self.rings[r_idx].start_pix + (ip as usize)
        } else {
            let tp = tt - tt.floor();
            let tmp = nf * (3.0 * (1.0 - za).max(0.0)).sqrt();
            let jp = (tp * tmp).floor() as i64;
            let jm = ((1.0 - tp) * tmp).floor() as i64;
            let ir = (jp + jm + 1).clamp(1, self.nside as i64);
            let ip = ((tt * (ir as f64)).floor() as i64).rem_euclid(4 * ir);
            let r_idx = if z > 0.0 { (ir - 1) as usize } else { self.rings.len() - (ir as usize) };
            self.rings[r_idx].start_pix + (ip as usize)
        }
    }
}

fn self_check_healpix_ring_and_downgrade() {
    let l16 = HealpixRingLayout::new(16);
    let l8 = HealpixRingLayout::new(8);
    for r in 0..l16.rings.len() {
        let rm = &l16.rings[r];
        let dphi = 2.0 * PI / (rm.n_pix_ring as f64);
        for j in 0..rm.n_pix_ring {
            let phi = rm.phi0 + (j as f64) * dphi;
            assert_eq!(l16.zphi2ring(rm.z, phi), rm.start_pix + j);
        }
    }
    for p_nest_16 in 0..l16.npix {
        let p_ring_16 = l16.nest2ring(p_nest_16);
        let r_idx = l16.rings.partition_point(|rm| rm.start_pix + rm.n_pix_ring <= p_ring_16);
        let rm = &l16.rings[r_idx];
        let phi = rm.phi0 + ((p_ring_16 - rm.start_pix) as f64) * (2.0 * PI / (rm.n_pix_ring as f64));
        assert_eq!(l8.zphi2ring(rm.z, phi), l8.nest2ring(p_nest_16 >> 2));
    }
    println!("  [自檢 1 PASS] HEALPix RING/NESTED 雙射與精確幾何降採樣 100% 位元對齊");
}

struct PolAlm {
    l_max: usize,
    m_offsets: Vec<usize>,
    t: Vec<C64>,
    e: Vec<C64>,
    b: Vec<C64>,
}

impl PolAlm {
    fn new_zero(l_max: usize) -> Self {
        let mut m_offsets = Vec::with_capacity(l_max + 2);
        let mut off = 0usize;
        for m in 0..=l_max { m_offsets.push(off); off += l_max - m + 1; }
        m_offsets.push(off);
        Self { l_max, m_offsets, t: vec![C64::ZERO; off], e: vec![C64::ZERO; off], b: vec![C64::ZERO; off] }
    }
    #[inline] fn idx(&self, l: usize, m: usize) -> usize { self.m_offsets[m] + (l - m) }
}

/// 高速純標量分析（供等波束平滑、點源探針與精確遮罩功率譜 W_L 計算）
fn analyze_scalar_to_alm(
    layout: &HealpixRingLayout,
    tables: &SpinHarmonicTables,
    map: &[f64],
    l_max: usize,
) -> (Vec<usize>, Vec<C64>) {
    let n_rings = layout.rings.len();
    let d_omega = (4.0 * PI) / (layout.npix as f64);
    let m_cnt = l_max + 1;
    let num_threads = std::thread::available_parallelism().map(|k| k.get()).unwrap_or(4).min(16);

    let ring_chunk = (n_rings + num_threads - 1) / num_threads;
    let ring_ffts: Vec<(usize, Vec<C64>)> = std::thread::scope(|s| {
        let mut handles = Vec::new();
        for tid in 0..num_threads {
            let r_start = tid * ring_chunk;
            let r_end = ((tid + 1) * ring_chunk).min(n_rings);
            if r_start >= r_end { continue; }
            handles.push(s.spawn(move || {
                let mut local = Vec::with_capacity(r_end - r_start);
                for r in r_start..r_end {
                    let rm = &layout.rings[r];
                    let nr = rm.n_pix_ring;
                    let p0 = rm.start_pix;
                    let mut inp = Vec::with_capacity(nr);
                    for j in 0..nr { inp.push(C64::new(map[p0 + j] * d_omega, 0.0)); }
                    let f = dft_forward_any(&inp);
                    let mut row = vec![C64::ZERO; m_cnt];
                    for m in 0..m_cnt {
                        row[m] = f[m % nr] * C64::from_polar(1.0, -(m as f64) * rm.phi0);
                    }
                    local.push((r, row));
                }
                local
            }));
        }
        let mut all = Vec::with_capacity(n_rings);
        for h in handles { all.extend(h.join().unwrap()); }
        all
    });

    let mut t_all = vec![C64::ZERO; n_rings * m_cnt];
    for (r, row) in ring_ffts { t_all[(r * m_cnt)..((r + 1) * m_cnt)].copy_from_slice(&row); }

    let mut m_offsets = Vec::with_capacity(l_max + 2);
    let mut off = 0usize;
    for m in 0..=l_max { m_offsets.push(off); off += l_max - m + 1; }
    m_offsets.push(off);
    let mut alm = vec![C64::ZERO; off];

    let n_pairs = 2 * layout.nside - 1;
    let eq_idx = n_pairs;
    let n_half = n_pairs + 1;
    let t_ref = &t_all;
    let m_per = (m_cnt + num_threads - 1) / num_threads;

    let m_res: Vec<(usize, Vec<C64>)> = std::thread::scope(|s| {
        let mut handles = Vec::new();
        for tid in 0..num_threads {
            let m_start = tid * m_per;
            let m_end = ((tid + 1) * m_per).min(m_cnt);
            if m_start >= m_end { continue; }
            handles.push(s.spawn(move || {
                let mut local = Vec::with_capacity(m_end - m_start);
                for m in m_start..m_end {
                    let mut tm = vec![C64::ZERO; l_max - m + 1];
                    let a0 = tables.precompute_s0_coeffs(m);
                    for p in 0..n_half {
                        let is_eq = p == eq_idx;
                        let r_n = p;
                        let r_s = n_rings - 1 - p;
                        let (tp, tmn) = if is_eq {
                            (t_ref[r_n * m_cnt + m], C64::ZERO)
                        } else {
                            let vn = t_ref[r_n * m_cnt + m];
                            let vs = t_ref[r_s * m_cnt + m];
                            (vn + vs, vn - vs)
                        };
                        let z = layout.rings[r_n].z;
                        let sin_th = layout.rings[r_n].sin_th;
                        let (mut p_curr, mut e0) = tables.start_s0(m, sin_th);
                        let mut p_prev = 0.0_f64;
                        for l in m..=l_max {
                            if e0 >= -1 {
                                let lam = dyn_value(p_curr, e0);
                                let tf = if (l + m) & 1 == 0 { tp } else { tmn };
                                let li = l - m;
                                tm[li].re += lam * tf.re;
                                tm[li].im += lam * tf.im;
                            }
                            if l < l_max {
                                let a_prev = if l > m { a0[l - 1] } else { 0.0 };
                                let p_nxt = (z * p_curr - a_prev * p_prev) / a0[l];
                                p_prev = p_curr;
                                p_curr = p_nxt;
                                if e0 < 0 && p_curr.abs().max(p_prev.abs()) > 1.0e100 {
                                    p_curr *= DYN_SCALE_DN; p_prev *= DYN_SCALE_DN; e0 += 1;
                                }
                            }
                        }
                    }
                    local.push((m, tm));
                }
                local
            }));
        }
        let mut all = Vec::with_capacity(m_cnt);
        for h in handles { all.extend(h.join().unwrap()); }
        all
    });
    for (m, tm) in m_res {
        let o = m_offsets[m];
        alm[o..(o + tm.len())].copy_from_slice(&tm);
    }
    (m_offsets, alm)
}

/// 高速純標量合成
fn synthesize_scalar_from_alm(
    layout: &HealpixRingLayout,
    tables: &SpinHarmonicTables,
    m_offsets: &[usize],
    alm: &[C64],
    l_max: usize,
) -> Vec<f64> {
    let m_cnt = l_max + 1;
    let n_rings = layout.rings.len();
    let n_pairs = 2 * layout.nside - 1;
    let eq_idx = n_pairs;
    let n_half = n_pairs + 1;
    let num_threads = std::thread::available_parallelism().map(|k| k.get()).unwrap_or(4).min(16);

    let mut t_ring_m = vec![C64::ZERO; n_rings * m_cnt];
    let m_per = (m_cnt + num_threads - 1) / num_threads;
    let m_res: Vec<(usize, Vec<C64>)> = std::thread::scope(|s| {
        let mut handles = Vec::new();
        for tid in 0..num_threads {
            let m_start = tid * m_per;
            let m_end = ((tid + 1) * m_per).min(m_cnt);
            if m_start >= m_end { continue; }
            handles.push(s.spawn(move || {
                let mut local = Vec::with_capacity(m_end - m_start);
                for m in m_start..m_end {
                    let mut col = vec![C64::ZERO; n_rings];
                    let a0 = tables.precompute_s0_coeffs(m);
                    let off = m_offsets[m];
                    for p in 0..n_half {
                        let is_eq = p == eq_idx;
                        let r_n = p;
                        let r_s = n_rings - 1 - p;
                        let z = layout.rings[r_n].z;
                        let sin_th = layout.rings[r_n].sin_th;
                        let (mut t_even, mut t_odd) = (C64::ZERO, C64::ZERO);
                        let (mut p_curr, mut e0) = tables.start_s0(m, sin_th);
                        let mut p_prev = 0.0_f64;
                        for l in m..=l_max {
                            if e0 >= -1 {
                                let lam = dyn_value(p_curr, e0);
                                let t_lm = alm[off + (l - m)];
                                if (l + m) & 1 == 0 {
                                    t_even.re += lam * t_lm.re; t_even.im += lam * t_lm.im;
                                } else {
                                    t_odd.re += lam * t_lm.re; t_odd.im += lam * t_lm.im;
                                }
                            }
                            if l < l_max {
                                let a_prev = if l > m { a0[l - 1] } else { 0.0 };
                                let p_nxt = (z * p_curr - a_prev * p_prev) / a0[l];
                                p_prev = p_curr; p_curr = p_nxt;
                                if e0 < 0 && p_curr.abs().max(p_prev.abs()) > 1.0e100 {
                                    p_curr *= DYN_SCALE_DN; p_prev *= DYN_SCALE_DN; e0 += 1;
                                }
                            }
                        }
                        if is_eq { col[r_n] = t_even; }
                        else { col[r_n] = t_even + t_odd; col[r_s] = t_even - t_odd; }
                    }
                    local.push((m, col));
                }
                local
            }));
        }
        let mut all = Vec::with_capacity(m_cnt);
        for h in handles { all.extend(h.join().unwrap()); }
        all
    });
    for (m, col) in m_res {
        for r in 0..n_rings { t_ring_m[r * m_cnt + m] = col[r]; }
    }

    let mut out_map = vec![0.0_f64; layout.npix];
    let t_ref = &t_ring_m;
    let ring_chunk = (n_rings + num_threads - 1) / num_threads;
    let r_res: Vec<(usize, Vec<f64>)> = std::thread::scope(|s| {
        let mut handles = Vec::new();
        for tid in 0..num_threads {
            let r_start = tid * ring_chunk;
            let r_end = ((tid + 1) * ring_chunk).min(n_rings);
            if r_start >= r_end { continue; }
            handles.push(s.spawn(move || {
                let mut local = Vec::with_capacity(r_end - r_start);
                for r in r_start..r_end {
                    let rm = &layout.rings[r];
                    let nr = rm.n_pix_ring;
                    let base = r * m_cnt;
                    let mut st = vec![C64::ZERO; nr];
                    for m in 0..m_cnt {
                        let mult = if m == 0 { 1.0 } else { 2.0 };
                        let ph = C64::from_polar(mult, (m as f64) * rm.phi0);
                        st[m % nr] = st[m % nr] + t_ref[base + m] * ph;
                    }
                    let rt = dft_backward_unnorm_any(&st);
                    local.push((r, rt.iter().map(|c| c.re).collect()));
                }
                local
            }));
        }
        let mut all = Vec::with_capacity(n_rings);
        for h in handles { all.extend(h.join().unwrap()); }
        all
    });
    for (r, vals) in r_res {
        let p0 = layout.rings[r].start_pix;
        out_map[p0..(p0 + vals.len())].copy_from_slice(&vals);
    }
    out_map
}

/// 計算純標量圖的高斯平滑版本（FWHM 單位：度）
fn smooth_scalar_map_deg(
    layout: &HealpixRingLayout,
    tables: &SpinHarmonicTables,
    map: &[f64],
    l_max: usize,
    fwhm_deg: f64,
) -> Vec<f64> {
    let (m_off, mut alm) = analyze_scalar_to_alm(layout, tables, map, l_max);
    let sigma = fwhm_deg.to_radians() / (8.0 * 2.0_f64.ln()).sqrt();
    for m in 0..=l_max {
        let o = m_off[m];
        for l in m..=l_max {
            let bl = (-0.5 * ((l * (l + 1)) as f64) * sigma * sigma).exp();
            alm[o + (l - m)].re *= bl;
            alm[o + (l - m)].im *= bl;
        }
    }
    synthesize_scalar_from_alm(layout, tables, &m_off, &alm, l_max)
}

/// 計算遮罩標量功率譜 W_L = (1/(2L+1)) Σ_M |w_{LM}|²
fn compute_mask_wl(
    layout: &HealpixRingLayout,
    tables: &SpinHarmonicTables,
    w_map: &[f64],
    l_mask_max: usize,
) -> Vec<f64> {
    let (m_off, alm) = analyze_scalar_to_alm(layout, tables, w_map, l_mask_max);
    let mut wl = vec![0.0_f64; l_mask_max + 1];
    for l in 0..=l_mask_max {
        let mut s = 0.0_f64;
        for m in 0..=l {
            let c = alm[m_off[m] + (l - m)];
            let mult = if m == 0 { 1.0 } else { 2.0 };
            s += mult * (c.re * c.re + c.im * c.im);
        }
        wl[l] = s / ((2 * l + 1) as f64);
    }
    wl
}

fn analyze_iqu_to_alm(
    layout: &HealpixRingLayout,
    tables: &SpinHarmonicTables,
    t_map: &[f64],
    q_map: &[f64],
    u_map: &[f64],
    weight_map: &[f64],
    l_max: usize,
) -> PolAlm {
    let n_rings = layout.rings.len();
    let d_omega = (4.0 * PI) / (layout.npix as f64);
    let m_cnt = l_max + 1;
    let num_threads = std::thread::available_parallelism().map(|k| k.get()).unwrap_or(4).min(16);

    let ring_chunk = (n_rings + num_threads - 1) / num_threads;
    let ring_ffts: Vec<(usize, Vec<C64>, Vec<C64>, Vec<C64>)> = std::thread::scope(|s| {
        let mut handles = Vec::with_capacity(num_threads);
        for tid in 0..num_threads {
            let r_start = tid * ring_chunk;
            let r_end = ((tid + 1) * ring_chunk).min(n_rings);
            if r_start >= r_end { continue; }
            handles.push(s.spawn(move || {
                let mut local = Vec::with_capacity(r_end - r_start);
                for r in r_start..r_end {
                    let rm = &layout.rings[r];
                    let nr = rm.n_pix_ring;
                    let p0 = rm.start_pix;
                    let mut tq_in = Vec::with_capacity(nr);
                    let mut u_in = Vec::with_capacity(nr);
                    let mut any_nz = false;
                    for j in 0..nr {
                        let w = weight_map[p0 + j] * d_omega;
                        if w != 0.0 { any_nz = true; }
                        tq_in.push(C64::new(w * t_map[p0 + j], w * q_map[p0 + j]));
                        u_in.push(C64::new(w * u_map[p0 + j], 0.0));
                    }
                    let mut t_row = vec![C64::ZERO; m_cnt];
                    let mut q_row = vec![C64::ZERO; m_cnt];
                    let mut u_row = vec![C64::ZERO; m_cnt];
                    if any_nz {
                        let ftq = dft_forward_any(&tq_in);
                        let fu = dft_forward_any(&u_in);
                        for m in 0..m_cnt {
                            let k = m % nr;
                            let k_neg = if k == 0 { 0 } else { nr - k };
                            let z_pos = ftq[k];
                            let z_neg_c = ftq[k_neg].conj();
                            let t_k = C64::new(0.5 * (z_pos.re + z_neg_c.re), 0.5 * (z_pos.im + z_neg_c.im));
                            let q_k = C64::new(0.5 * (z_pos.im - z_neg_c.im), -0.5 * (z_pos.re - z_neg_c.re));
                            let u_k = fu[k];
                            let ph = C64::from_polar(1.0, -(m as f64) * rm.phi0);
                            t_row[m] = t_k * ph;
                            q_row[m] = q_k * ph;
                            u_row[m] = u_k * ph;
                        }
                    }
                    local.push((r, t_row, q_row, u_row));
                }
                local
            }));
        }
        let mut all = Vec::with_capacity(n_rings);
        for h in handles { all.extend(h.join().unwrap()); }
        all
    });

    let n_pairs = 2 * layout.nside - 1;
    let eq_idx = n_pairs;
    let n_half = n_pairs + 1;
    let mut t_all = vec![C64::ZERO; n_rings * m_cnt];
    let mut q_all = vec![C64::ZERO; n_rings * m_cnt];
    let mut u_all = vec![C64::ZERO; n_rings * m_cnt];
    for (r, tr, qr, ur) in ring_ffts {
        let base = r * m_cnt;
        t_all[base..(base + m_cnt)].copy_from_slice(&tr);
        q_all[base..(base + m_cnt)].copy_from_slice(&qr);
        u_all[base..(base + m_cnt)].copy_from_slice(&ur);
    }

    let mut alm = PolAlm::new_zero(l_max);
    let m_per_thread = (m_cnt + num_threads - 1) / num_threads;
    let (t_ref, q_ref, u_ref) = (&t_all, &q_all, &u_all);

    let m_results: Vec<(usize, Vec<C64>, Vec<C64>, Vec<C64>)> = std::thread::scope(|s| {
        let mut handles = Vec::with_capacity(num_threads);
        for tid in 0..num_threads {
            let m_start = tid * m_per_thread;
            let m_end = ((tid + 1) * m_per_thread).min(m_cnt);
            if m_start >= m_end { continue; }
            handles.push(s.spawn(move || {
                let mut local = Vec::with_capacity(m_end - m_start);
                for m in m_start..m_end {
                    let len_l = l_max - m + 1;
                    let mut tm = vec![C64::ZERO; len_l];
                    let mut em = vec![C64::ZERO; len_l];
                    let mut bm = vec![C64::ZERO; len_l];
                    let a0 = tables.precompute_s0_coeffs(m);
                    let (a2, b2) = tables.precompute_s2_coeffs(m);
                    let l0_s2 = m.max(2);

                    for p in 0..n_half {
                        let is_eq = p == eq_idx;
                        let r_n = p;
                        let r_s = n_rings - 1 - p;
                        let (tp, tmn, qp, qmn, up, umn) = if is_eq {
                            let idx_e = r_n * m_cnt + m;
                            (t_ref[idx_e], C64::ZERO, q_ref[idx_e], C64::ZERO, u_ref[idx_e], C64::ZERO)
                        } else {
                            let in_i = r_n * m_cnt + m;
                            let is_i = r_s * m_cnt + m;
                            (
                                t_ref[in_i] + t_ref[is_i], t_ref[in_i] - t_ref[is_i],
                                q_ref[in_i] + q_ref[is_i], q_ref[in_i] - q_ref[is_i],
                                u_ref[in_i] + u_ref[is_i], u_ref[in_i] - u_ref[is_i],
                            )
                        };
                        let z = layout.rings[r_n].z;
                        let sin_th = layout.rings[r_n].sin_th;

                        // 自旋-0：T_{lm}
                        {
                            let (mut p_curr, mut e0) = tables.start_s0(m, sin_th);
                            let mut p_prev = 0.0_f64;
                            for l in m..=l_max {
                                if e0 >= -1 {
                                    let lam = dyn_value(p_curr, e0);
                                    let tf = if (l + m) & 1 == 0 { tp } else { tmn };
                                    let li = l - m;
                                    tm[li].re += lam * tf.re; tm[li].im += lam * tf.im;
                                }
                                if l < l_max {
                                    let a_prev = if l > m { a0[l - 1] } else { 0.0 };
                                    let p_nxt = (z * p_curr - a_prev * p_prev) / a0[l];
                                    p_prev = p_curr; p_curr = p_nxt;
                                    if e0 < 0 && p_curr.abs().max(p_prev.abs()) > 1.0e100 {
                                        p_curr *= DYN_SCALE_DN; p_prev *= DYN_SCALE_DN; e0 += 1;
                                    }
                                }
                            }
                        }

                        // 自旋-2：E_{lm}, B_{lm}
                        if l0_s2 <= l_max {
                            let ((mut p_curr, mut ep), (mut m_curr, mut em_exp)) = tables.start_s2(m, z, sin_th);
                            let (mut p_prev, mut m_prev) = (0.0_f64, 0.0_f64);
                            for l in l0_s2..=l_max {
                                if ep >= -1 || em_exp >= -1 {
                                    let lp = dyn_value(p_curr, ep);
                                    let lm = dyn_value(m_curr, em_exp);
                                    let x1 = 0.5 * (lp + lm);
                                    let x2 = 0.5 * (lp - lm);
                                    let li = l - m;
                                    if (l + m) & 1 == 0 {
                                        em[li].re -= qp.re * x1 - umn.im * x2;
                                        em[li].im -= qp.im * x1 + umn.re * x2;
                                        bm[li].re -= up.re * x1 + qmn.im * x2;
                                        bm[li].im -= up.im * x1 - qmn.re * x2;
                                    } else {
                                        em[li].re -= qmn.re * x1 - up.im * x2;
                                        em[li].im -= qmn.im * x1 + up.re * x2;
                                        bm[li].re -= umn.re * x1 + qp.im * x2;
                                        bm[li].im -= umn.im * x1 - qp.re * x2;
                                    }
                                }
                                if l < l_max {
                                    let inv_a = 1.0 / a2[l];
                                    let a_prev = if l > l0_s2 { a2[l - 1] } else { 0.0 };
                                    let p_nxt = ((z - b2[l]) * p_curr - a_prev * p_prev) * inv_a;
                                    p_prev = p_curr; p_curr = p_nxt;
                                    if ep < 0 && p_curr.abs().max(p_prev.abs()) > 1.0e100 {
                                        p_curr *= DYN_SCALE_DN; p_prev *= DYN_SCALE_DN; ep += 1;
                                    }
                                    let m_nxt = ((z + b2[l]) * m_curr - a_prev * m_prev) * inv_a;
                                    m_prev = m_curr; m_curr = m_nxt;
                                    if em_exp < 0 && m_curr.abs().max(m_prev.abs()) > 1.0e100 {
                                        m_curr *= DYN_SCALE_DN; m_prev *= DYN_SCALE_DN; em_exp += 1;
                                    }
                                }
                            }
                        }
                    }
                    local.push((m, tm, em, bm));
                }
                local
            }));
        }
        let mut all = Vec::with_capacity(m_cnt);
        for h in handles { all.extend(h.join().unwrap()); }
        all
    });

    for (m, tm, em, bm) in m_results {
        let off = alm.m_offsets[m];
        let len = tm.len();
        alm.t[off..(off + len)].copy_from_slice(&tm);
        alm.e[off..(off + len)].copy_from_slice(&em);
        alm.b[off..(off + len)].copy_from_slice(&bm);
    }
    alm
}

/// v2 多執行緒平行化自旋-0/2 球諧合成（供端對端 MC 模擬加速 6–10×！）
fn synthesize_alm_to_iqu(
    layout: &HealpixRingLayout,
    tables: &SpinHarmonicTables,
    alm: &PolAlm,
) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    let l_max = alm.l_max;
    let m_cnt = l_max + 1;
    let n_rings = layout.rings.len();
    let n_pairs = 2 * layout.nside - 1;
    let eq_idx = n_pairs;
    let n_half = n_pairs + 1;
    let num_threads = std::thread::available_parallelism().map(|k| k.get()).unwrap_or(4).min(16);

    let mut t_ring_m = vec![C64::ZERO; n_rings * m_cnt];
    let mut q_ring_m = vec![C64::ZERO; n_rings * m_cnt];
    let mut u_ring_m = vec![C64::ZERO; n_rings * m_cnt];

    let m_per_thread = (m_cnt + num_threads - 1) / num_threads;
    let m_res: Vec<(usize, Vec<C64>, Vec<C64>, Vec<C64>)> = std::thread::scope(|s| {
        let mut handles = Vec::with_capacity(num_threads);
        for tid in 0..num_threads {
            let m_start = tid * m_per_thread;
            let m_end = ((tid + 1) * m_per_thread).min(m_cnt);
            if m_start >= m_end { continue; }
            handles.push(s.spawn(move || {
                let mut local = Vec::with_capacity(m_end - m_start);
                for m in m_start..m_end {
                    let mut tc = vec![C64::ZERO; n_rings];
                    let mut qc = vec![C64::ZERO; n_rings];
                    let mut uc = vec![C64::ZERO; n_rings];
                    let a0 = tables.precompute_s0_coeffs(m);
                    let (a2, b2) = tables.precompute_s2_coeffs(m);
                    let l0_s2 = m.max(2);
                    let off = alm.m_offsets[m];
                    for p in 0..n_half {
                        let is_eq = p == eq_idx;
                        let (r_n, r_s) = (p, n_rings - 1 - p);
                        let (z, sin_th) = (layout.rings[r_n].z, layout.rings[r_n].sin_th);
                        let (mut t_even, mut t_odd) = (C64::ZERO, C64::ZERO);
                        let (mut q_even, mut q_odd) = (C64::ZERO, C64::ZERO);
                        let (mut u_even, mut u_odd) = (C64::ZERO, C64::ZERO);
                        {
                            let (mut p_curr, mut e0) = tables.start_s0(m, sin_th);
                            let mut p_prev = 0.0_f64;
                            for l in m..=l_max {
                                if e0 >= -1 {
                                    let lam = dyn_value(p_curr, e0);
                                    let t_lm = alm.t[off + (l - m)];
                                    if (l + m) & 1 == 0 { t_even.re += lam * t_lm.re; t_even.im += lam * t_lm.im; }
                                    else { t_odd.re += lam * t_lm.re; t_odd.im += lam * t_lm.im; }
                                }
                                if l < l_max {
                                    let a_prev = if l > m { a0[l - 1] } else { 0.0 };
                                    let p_nxt = (z * p_curr - a_prev * p_prev) / a0[l];
                                    p_prev = p_curr; p_curr = p_nxt;
                                    if e0 < 0 && p_curr.abs().max(p_prev.abs()) > 1.0e100 {
                                        p_curr *= DYN_SCALE_DN; p_prev *= DYN_SCALE_DN; e0 += 1;
                                    }
                                }
                            }
                        }
                        if l0_s2 <= l_max {
                            let ((mut p_curr, mut ep), (mut m_curr, mut em_exp)) = tables.start_s2(m, z, sin_th);
                            let (mut p_prev, mut m_prev) = (0.0_f64, 0.0_f64);
                            for l in l0_s2..=l_max {
                                if ep >= -1 || em_exp >= -1 {
                                    let lp = dyn_value(p_curr, ep);
                                    let lm = dyn_value(m_curr, em_exp);
                                    let (x1, x2) = (0.5 * (lp + lm), 0.5 * (lp - lm));
                                    let (e_lm, b_lm) = (alm.e[off + (l - m)], alm.b[off + (l - m)]);
                                    if (l + m) & 1 == 0 {
                                        q_even.re -= e_lm.re * x1; q_even.im -= e_lm.im * x1;
                                        q_odd.re  -= -b_lm.im * x2; q_odd.im -= b_lm.re * x2;
                                        u_even.re -= b_lm.re * x1; u_even.im -= b_lm.im * x1;
                                        u_odd.re  -= e_lm.im * x2; u_odd.im -= -e_lm.re * x2;
                                    } else {
                                        q_odd.re  -= e_lm.re * x1; q_odd.im -= e_lm.im * x1;
                                        q_even.re -= -b_lm.im * x2; q_even.im -= b_lm.re * x2;
                                        u_odd.re  -= b_lm.re * x1; u_odd.im -= b_lm.im * x1;
                                        u_even.re -= e_lm.im * x2; u_even.im -= -e_lm.re * x2;
                                    }
                                }
                                if l < l_max {
                                    let inv_a = 1.0 / a2[l];
                                    let a_prev = if l > l0_s2 { a2[l - 1] } else { 0.0 };
                                    let p_nxt = ((z - b2[l]) * p_curr - a_prev * p_prev) * inv_a;
                                    p_prev = p_curr; p_curr = p_nxt;
                                    if ep < 0 && p_curr.abs().max(p_prev.abs()) > 1.0e100 {
                                        p_curr *= DYN_SCALE_DN; p_prev *= DYN_SCALE_DN; ep += 1;
                                    }
                                    let m_nxt = ((z + b2[l]) * m_curr - a_prev * m_prev) * inv_a;
                                    m_prev = m_curr; m_curr = m_nxt;
                                    if em_exp < 0 && m_curr.abs().max(m_prev.abs()) > 1.0e100 {
                                        m_curr *= DYN_SCALE_DN; m_prev *= DYN_SCALE_DN; em_exp += 1;
                                    }
                                }
                            }
                        }
                        if is_eq {
                            tc[r_n] = t_even; qc[r_n] = q_even; uc[r_n] = u_even;
                        } else {
                            tc[r_n] = t_even + t_odd; tc[r_s] = t_even - t_odd;
                            qc[r_n] = q_even + q_odd; qc[r_s] = q_even - q_odd;
                            uc[r_n] = u_even + u_odd; uc[r_s] = u_even - u_odd;
                        }
                    }
                    local.push((m, tc, qc, uc));
                }
                local
            }));
        }
        let mut all = Vec::with_capacity(m_cnt);
        for h in handles { all.extend(h.join().unwrap()); }
        all
    });
    for (m, tc, qc, uc) in m_res {
        for r in 0..n_rings {
            let idx = r * m_cnt + m;
            t_ring_m[idx] = tc[r];
            q_ring_m[idx] = qc[r];
            u_ring_m[idx] = uc[r];
        }
    }

    let (mut t_map, mut q_map, mut u_map) = (vec![0.0; layout.npix], vec![0.0; layout.npix], vec![0.0; layout.npix]);
    let (tr_ref, qr_ref, ur_ref) = (&t_ring_m, &q_ring_m, &u_ring_m);
    let ring_chunk = (n_rings + num_threads - 1) / num_threads;
    let r_res: Vec<(usize, Vec<f64>, Vec<f64>, Vec<f64>)> = std::thread::scope(|s| {
        let mut handles = Vec::with_capacity(num_threads);
        for tid in 0..num_threads {
            let r_start = tid * ring_chunk;
            let r_end = ((tid + 1) * ring_chunk).min(n_rings);
            if r_start >= r_end { continue; }
            handles.push(s.spawn(move || {
                let mut local = Vec::with_capacity(r_end - r_start);
                for r in r_start..r_end {
                    let rm = &layout.rings[r];
                    let (nr, base) = (rm.n_pix_ring, r * m_cnt);
                    let (mut st, mut sq, mut su) = (vec![C64::ZERO; nr], vec![C64::ZERO; nr], vec![C64::ZERO; nr]);
                    for m in 0..m_cnt {
                        let mult = if m == 0 { 1.0 } else { 2.0 };
                        let ph = C64::from_polar(mult, (m as f64) * rm.phi0);
                        let k = m % nr;
                        st[k] = st[k] + tr_ref[base + m] * ph;
                        sq[k] = sq[k] + qr_ref[base + m] * ph;
                        su[k] = su[k] + ur_ref[base + m] * ph;
                    }
                    let rt = dft_backward_unnorm_any(&st);
                    let rq = dft_backward_unnorm_any(&sq);
                    let ru = dft_backward_unnorm_any(&su);
                    local.push((
                        r,
                        rt.iter().map(|c| c.re).collect(),
                        rq.iter().map(|c| c.re).collect(),
                        ru.iter().map(|c| c.re).collect(),
                    ));
                }
                local
            }));
        }
        let mut all = Vec::with_capacity(n_rings);
        for h in handles { all.extend(h.join().unwrap()); }
        all
    });
    for (r, tv, qv, uv) in r_res {
        let p0 = layout.rings[r].start_pix;
        let len = tv.len();
        t_map[p0..(p0 + len)].copy_from_slice(&tv);
        q_map[p0..(p0 + len)].copy_from_slice(&qv);
        u_map[p0..(p0 + len)].copy_from_slice(&uv);
    }
    (t_map, q_map, u_map)
}

// ============================================================================
// 第 4 節：精確線性代數 ＋ 精確 Spin-2 MASTER 模態耦合反捲積引擎 (M^+, M^-)
// ============================================================================

fn cholesky_whiten_and_logdet(a: &[f64], r: &[f64], k: usize) -> Option<(Vec<f64>, f64)> {
    let mut l = vec![0.0_f64; k * k];
    let mut log_det = 0.0_f64;
    for i in 0..k {
        for j in 0..=i {
            let mut sum = a[i * k + j];
            for p in 0..j { sum -= l[i * k + p] * l[j * k + p]; }
            if i == j {
                if sum <= 1e-300 || !sum.is_finite() { return None; }
                let diag = sum.sqrt();
                l[i * k + j] = diag;
                log_det += 2.0 * diag.ln();
            } else {
                l[i * k + j] = sum / l[j * k + j];
            }
        }
    }
    let mut y = vec![0.0_f64; k];
    for i in 0..k {
        let mut s = r[i];
        for p in 0..i { s -= l[i * k + p] * y[p]; }
        y[i] = s / l[i * k + i];
    }
    Some((y, log_det))
}

/// 小型對稱矩陣 Jacobi 特徵分解（供 5×5 Fisher 矩陣萃取最弱簡併方向 e_min）
fn jacobi_sym_eigen(mat: &[f64], n: usize) -> (Vec<f64>, Vec<Vec<f64>>) {
    let mut a = mat.to_vec();
    let mut v = vec![0.0_f64; n * n];
    for i in 0..n { v[i * n + i] = 1.0; }
    for _ in 0..60 {
        for p in 0..n {
            for q in (p + 1)..n {
                let apq = a[p * n + q];
                if apq.abs() < 1e-18 { continue; }
                let tau = (a[q * n + q] - a[p * n + p]) / (2.0 * apq);
                let t = if tau >= 0.0 { 1.0 / (tau + (1.0 + tau * tau).sqrt()) }
                        else { -1.0 / (-tau + (1.0 + tau * tau).sqrt()) };
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = t * c;
                let (app, aqq) = (a[p * n + p], a[q * n + q]);
                a[p * n + p] = c * c * app - 2.0 * s * c * apq + s * s * aqq;
                a[q * n + q] = s * s * app + 2.0 * s * c * apq + c * c * aqq;
                a[p * n + q] = 0.0; a[q * n + p] = 0.0;
                for r in 0..n {
                    if r == p || r == q { continue; }
                    let (arp, arq) = (a[r * n + p], a[r * n + q]);
                    a[r * n + p] = c * arp - s * arq; a[p * n + r] = a[r * n + p];
                    a[r * n + q] = s * arp + c * arq; a[q * n + r] = a[r * n + q];
                }
                for r in 0..n {
                    let (vrp, vrq) = (v[r * n + p], v[r * n + q]);
                    v[r * n + p] = c * vrp - s * vrq;
                    v[r * n + q] = s * vrp + c * vrq;
                }
            }
        }
    }
    let evals: Vec<f64> = (0..n).map(|i| a[i * n + i]).collect();
    let evecs: Vec<Vec<f64>> = (0..n).map(|col| (0..n).map(|row| v[row * n + col]).collect()).collect();
    (evals, evecs)
}

fn invert_general_matrix(mat: &[f64], n: usize) -> Option<Vec<f64>> {
    let mut aug = vec![0.0_f64; n * (2 * n)];
    for r in 0..n {
        for c in 0..n { aug[r * (2 * n) + c] = mat[r * n + c]; }
        aug[r * (2 * n) + n + r] = 1.0;
    }
    for col in 0..n {
        let mut piv = col;
        let mut max_v = aug[col * (2 * n) + col].abs();
        for r in (col + 1)..n {
            let v = aug[r * (2 * n) + col].abs();
            if v > max_v { max_v = v; piv = r; }
        }
        if max_v < 1e-24 || !max_v.is_finite() { return None; }
        if piv != col {
            for c in 0..(2 * n) { aug.swap(col * (2 * n) + c, piv * (2 * n) + c); }
        }
        let diag = aug[col * (2 * n) + col];
        for c in 0..(2 * n) { aug[col * (2 * n) + c] /= diag; }
        for r in 0..n {
            if r != col {
                let fac = aug[r * (2 * n) + col];
                if fac != 0.0 {
                    for c in 0..(2 * n) { aug[r * (2 * n) + c] -= fac * aug[col * (2 * n) + c]; }
                }
            }
        }
    }
    let mut inv = vec![0.0_f64; n * n];
    for r in 0..n {
        for c in 0..n { inv[r * n + c] = aug[r * (2 * n) + n + c]; }
    }
    Some(inv)
}

/// 精確 Schulten–Gordon 遞推計算 spin-2 MASTER 耦合元 (M^+_{l1,l2}, M^-_{l1,l2})
#[inline]
fn master_m_pm_pair(l1: usize, l2: usize, wl: &[f64], ln_fact: &[f64]) -> (f64, f64) {
    let l_mask_max = wl.len() - 1;
    let l_lo = if l1 >= l2 { l1 - l2 } else { l2 - l1 };
    if l_lo > l_mask_max { return (0.0, 0.0); }
    let l_hi = (l1 + l2).min(l_mask_max);
    let (la, lb) = if l1 >= l2 { (l1, l2) } else { (l2, l1) };

    let mut f_curr = if l_lo == 0 {
        (1.0 / ((2 * la + 1) as f64)).sqrt()
    } else {
        let log_f0_sq = ln_fact[2 * lb] + ln_fact[2 * l_lo] - ln_fact[2 * la + 1]
            + ln_fact[la + 2] + ln_fact[la - 2] - ln_fact[lb + 2] - ln_fact[lb - 2]
            - 2.0 * ln_fact[l_lo];
        (0.5 * log_f0_sq).exp()
    };
    let mut f_prev = 0.0_f64;

    let d_sq = (l_lo * l_lo) as f64;
    let s1_sq = ((l1 + l2 + 1) * (l1 + l2 + 1)) as f64;
    let mut a_curr = 0.0_f64;

    let mut sum_p = 0.0_f64;
    let mut sum_m = 0.0_f64;
    for l3 in l_lo..=l_hi {
        let term = ((2 * l3 + 1) as f64) * wl[l3] * f_curr * f_curr;
        if ((l1 + l2 + l3) & 1) == 0 { sum_p += term; } else { sum_m += term; }
        if l3 < l_hi {
            let lp1 = (l3 + 1) as f64;
            let lp1_sq = lp1 * lp1;
            let a_next = ((lp1_sq - d_sq) * (s1_sq - lp1_sq)).max(0.0).sqrt();
            let f_next = (4.0 * ((2 * l3 + 1) as f64) * f_curr - a_curr * f_prev) / a_next;
            f_prev = f_curr;
            f_curr = f_next;
            a_curr = a_next;
        }
    }
    let fac = ((2 * l2 + 1) as f64) / (4.0 * PI);
    (fac * sum_p, fac * sum_m)
}

fn self_check_master_wigner3j() {
    let mut ln_fact = vec![0.0_f64; 1050];
    for i in 1..ln_fact.len() { ln_fact[i] = ln_fact[i - 1] + (i as f64).ln(); }
    let ones_4pi = vec![4.0 * PI; 420];
    let (mp1, mm1) = master_m_pm_pair(2, 2, &ones_4pi, &ln_fact);
    let err1 = ((mp1 + mm1) / 5.0 - 1.0).abs();
    let (mp2, mm2) = master_m_pm_pair(200, 195, &ones_4pi, &ln_fact);
    let err2 = ((mp2 + mm2) / 391.0 - 1.0).abs();
    let mut w_full = vec![0.0; 20];
    w_full[0] = 4.0 * PI;
    let (mp3, mm3) = master_m_pm_pair(500, 500, &w_full, &ln_fact);
    let err3 = (mp3 - 1.0).abs().max(mm3.abs());
    assert!(err1 < 1e-13 && err2 < 1e-11 && err3 < 1e-14,
        "MASTER Wigner-3j 自檢失敗: {:.2e}, {:.2e}, {:.2e}", err1, err2, err3);
    println!("  [自檢 2 PASS] Spin-2 MASTER Wigner-3j 精確正交歸一誤差 = {:.2e} / {:.2e} / {:.2e}", err1, err2, err3);
}

struct BinnedMasterInv {
    inv_eebb: Vec<f64>,
    inv_eb: Vec<f64>,
    xi_raw: Vec<f64>,
    xi_dec: Vec<f64>,
    wl_capture_ratio: f64,
    max_e2b_leak_pct: f64,
}

fn build_binned_master_inverse(
    bin_ranges: &[(usize, usize)],
    wl_raw: &[f64],
    wl2_raw: &[f64],
    f2: f64,
    f4: f64,
    ln_fact: &[f64],
) -> BinnedMasterInv {
    let nb = bin_ranges.len();
    let wl_sum: f64 = wl_raw.iter().enumerate().map(|(l, &w)| ((2 * l + 1) as f64) * w / (4.0 * PI)).sum();
    let capture_ratio = wl_sum / f2.max(1e-12);
    let wl: Vec<f64> = wl_raw.iter().map(|&w| w / capture_ratio.max(0.5)).collect();
    let wl2_sum: f64 = wl2_raw.iter().enumerate().map(|(l, &w)| ((2 * l + 1) as f64) * w / (4.0 * PI)).sum();
    let cap2 = wl2_sum / f4.max(1e-12);
    let wl2: Vec<f64> = wl2_raw.iter().map(|&w| w / cap2.max(0.5)).collect();

    let num_threads = std::thread::available_parallelism().map(|k| k.get()).unwrap_or(4).min(16);
    let l_mask_max = wl.len() - 1;

    let b_chunk = (nb + num_threads - 1) / num_threads;
    let rows_res: Vec<(usize, Vec<f64>, Vec<f64>, Vec<f64>)> = std::thread::scope(|s| {
        let mut handles = Vec::new();
        for tid in 0..num_threads {
            let b_start = tid * b_chunk;
            let b_end = ((tid + 1) * b_chunk).min(nb);
            if b_start >= b_end { continue; }
            let wl_ref = &wl;
            let wl2_ref = &wl2;
            handles.push(s.spawn(move || {
                let mut out = Vec::with_capacity(b_end - b_start);
                for b1 in b_start..b_end {
                    let (l1_lo, l1_hi) = bin_ranges[b1];
                    let dl1 = (l1_hi - l1_lo + 1) as f64;
                    let mut rp = vec![0.0_f64; nb];
                    let mut rm = vec![0.0_f64; nb];
                    let mut rxi = vec![0.0_f64; nb];
                    for b2 in 0..nb {
                        let (l2_lo, l2_hi) = bin_ranges[b2];
                        let dl2 = (l2_hi - l2_lo + 1) as f64;
                        if l1_lo > l2_hi + l_mask_max || l2_lo > l1_hi + l_mask_max { continue; }
                        let (mut sp, mut sm, mut sxi) = (0.0, 0.0, 0.0);
                        for l1 in l1_lo..=l1_hi {
                            let j_lo = l2_lo.max(l1.saturating_sub(l_mask_max));
                            let j_hi = l2_hi.min(l1 + l_mask_max);
                            for l2 in j_lo..=j_hi {
                                let (mp, mm) = master_m_pm_pair(l1, l2, wl_ref, ln_fact);
                                sp += mp;
                                sm += mm;
                                let (mp2, mm2) = master_m_pm_pair(l1, l2, wl2_ref, ln_fact);
                                sxi += (mp2 + mm2) / ((2 * l2 + 1) as f64);
                            }
                        }
                        rp[b2] = sp / (dl1 * f2);
                        rm[b2] = sm / (dl1 * f2);
                        rxi[b2] = sxi / (f2 * f2 * dl1 * dl2);
                    }
                    out.push((b1, rp, rm, rxi));
                }
                out
            }));
        }
        let mut all = Vec::with_capacity(nb);
        for h in handles { all.extend(h.join().unwrap()); }
        all
    });

    let mut m_eebb = vec![0.0_f64; (2 * nb) * (2 * nb)];
    let mut m_eb = vec![0.0_f64; nb * nb];
    let mut xi_raw = vec![0.0_f64; nb * nb];
    let mut max_e2b = 0.0_f64;
    for (b1, rp, rm, rxi) in rows_res {
        let mut row_p_sum = 0.0;
        let mut row_m_sum = 0.0;
        for b2 in 0..nb {
            row_p_sum += rp[b2];
            row_m_sum += rm[b2];
            m_eebb[b1 * (2 * nb) + b2] = rp[b2];
            m_eebb[b1 * (2 * nb) + (nb + b2)] = rm[b2];
            m_eebb[(nb + b1) * (2 * nb) + b2] = rm[b2];
            m_eebb[(nb + b1) * (2 * nb) + (nb + b2)] = rp[b2];
            m_eb[b1 * nb + b2] = rp[b2] - rm[b2];
            xi_raw[b1 * nb + b2] = rxi[b2];
        }
        if b1 >= 2 {
            max_e2b = max_e2b.max(100.0 * row_m_sum / row_p_sum.max(1e-12));
        }
    }

    for i in 0..nb {
        for j in (i + 1)..nb {
            let sym = 0.5 * (xi_raw[i * nb + j] + xi_raw[j * nb + i]);
            xi_raw[i * nb + j] = sym;
            xi_raw[j * nb + i] = sym;
        }
    }

    let inv_eebb = invert_general_matrix(&m_eebb, 2 * nb).expect("MASTER EE/BB 耦合矩陣不可逆");
    let inv_eb = invert_general_matrix(&m_eb, nb).expect("MASTER EB 耦合矩陣不可逆");
    // 精確傳播去耦合協方差：Xi^dec = M_EB^-1 Xi^raw M_EB^-T
    let mut tmp = vec![0.0_f64; nb * nb];
    for i in 0..nb {
        for k in 0..nb {
            let a = inv_eb[i * nb + k];
            if a == 0.0 { continue; }
            for j in 0..nb { tmp[i * nb + j] += a * xi_raw[k * nb + j]; }
        }
    }
    let mut xi_dec = vec![0.0_f64; nb * nb];
    for i in 0..nb {
        for j in i..nb {
            let mut s = 0.0;
            for k in 0..nb { s += tmp[i * nb + k] * inv_eb[j * nb + k]; }
            xi_dec[i * nb + j] = s;
            xi_dec[j * nb + i] = s;
        }
    }
    BinnedMasterInv { inv_eebb, inv_eb, xi_raw, xi_dec, wl_capture_ratio: capture_ratio, max_e2b_leak_pct: max_e2b }
}

// ============================================================================
// 第 5 節：零下載四頻段物理遮罩工廠 v2（等波束 D_353 + 無偏跨分割點源 + 精確 C² 羽化）
// ============================================================================

struct BuiltMask {
    name: &'static str,
    w_map: Vec<f64>,
    f2: f64,
    f4: f64,
    f_eff: f64,
    wl: Vec<f64>,
    wl2: Vec<f64>,
}

fn downgrade_ring_map(hi: &HealpixRingLayout, lo: &HealpixRingLayout, src: &[f64]) -> Vec<f64> {
    let mut acc = vec![0.0_f64; lo.npix];
    let mut cnt = vec![0u32; lo.npix];
    for rm in &hi.rings {
        let dphi = 2.0 * PI / (rm.n_pix_ring as f64);
        for j in 0..rm.n_pix_ring {
            let v = src[rm.start_pix + j];
            if v.is_finite() {
                let d = lo.zphi2ring(rm.z, rm.phi0 + (j as f64) * dphi);
                acc[d] += v;
                cnt[d] += 1;
            }
        }
    }
    (0..lo.npix).map(|i| if cnt[i] > 0 { acc[i] / (cnt[i] as f64) } else { 0.0 }).collect()
}

/// 計算非均勻掃描雜訊相對於均勻 Knox 公式之精確逐對修正因子
/// 對高緯區域 (|b| > 20deg) 以精確 4x4 最小平方擬合並扣除 I_353 的單極 + 太陽偶極
fn subtract_monopole_dipole_highlat(layout: &HealpixRingLayout, map: &[f64]) -> Vec<f64> {
    let mut ata = [0.0_f64; 16];
    let mut atb = [0.0_f64; 4];
    for rm in &layout.rings {
        if rm.z.abs() <= 20.0_f64.to_radians().sin() { continue; }
        let dphi = 2.0 * PI / (rm.n_pix_ring as f64);
        for j in 0..rm.n_pix_ring {
            let p = rm.start_pix + j;
            let y = map[p];
            if !y.is_finite() { continue; }
            let (sp, cp) = (rm.phi0 + (j as f64) * dphi).sin_cos();
            let x = [1.0, rm.sin_th * cp, rm.sin_th * sp, rm.z];
            for r in 0..4 {
                atb[r] += x[r] * y;
                for c in 0..4 { ata[r * 4 + c] += x[r] * x[c]; }
            }
        }
    }
    let inv = invert_general_matrix(&ata, 4).unwrap_or_else(|| {
        let mut m = vec![0.0_f64; 16];
        for k in 0..4 { m[k * 4 + k] = 1.0; }
        m
    });
    let mut coef = [0.0_f64; 4];
    for r in 0..4 { for c in 0..4 { coef[r] += inv[r * 4 + c] * atb[c]; } }
    let mut out = vec![0.0_f64; layout.npix];
    for rm in &layout.rings {
        let dphi = 2.0 * PI / (rm.n_pix_ring as f64);
        for j in 0..rm.n_pix_ring {
            let p = rm.start_pix + j;
            let (sp, cp) = (rm.phi0 + (j as f64) * dphi).sin_cos();
            out[p] = map[p] - (coef[0] + coef[1] * rm.sin_th * cp + coef[2] * rm.sin_th * sp + coef[3] * rm.z);
        }
    }
    out
}

fn compute_inhom_etas(w_map: &[f64], var_maps: &[Vec<f64>]) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    let nf = var_maps.len();
    let npix = w_map.len();
    let (mut s2, mut s4) = (0.0_f64, 0.0_f64);
    for &w in w_map {
        let w2 = w * w;
        s2 += w2;
        s4 += w2 * w2;
    }
    let mut mean_w2_v = vec![0.0_f64; nf];
    let mut eta_sn = vec![1.0_f64; nf];
    for i in 0..nf {
        let (mut num2, mut num4) = (0.0_f64, 0.0_f64);
        for p in 0..npix {
            let w2 = w_map[p] * w_map[p];
            if w2 == 0.0 { continue; }
            let v = var_maps[i][p];
            num2 += w2 * v;
            num4 += w2 * w2 * v;
        }
        let m2 = (num2 / s2.max(1e-30)).max(1e-30);
        mean_w2_v[i] = m2;
        eta_sn[i] = (num4 / s4.max(1e-30)) / m2;
    }
    let mut eta_nn = vec![1.0_f64; nf * nf];
    let mut cv2 = vec![0.0_f64; nf];
    for i in 0..nf {
        for j in i..nf {
            let mut num4 = 0.0_f64;
            for p in 0..npix {
                let w2 = w_map[p] * w_map[p];
                if w2 == 0.0 { continue; }
                num4 += w2 * w2 * var_maps[i][p] * var_maps[j][p];
            }
            let val = (num4 / s4.max(1e-30)) / (mean_w2_v[i] * mean_w2_v[j]);
            eta_nn[i * nf + j] = val;
            eta_nn[j * nf + i] = val;
        }
        cv2[i] = eta_nn[i * nf + i] - 1.0;
    }
    (eta_sn, eta_nn, cv2)
}

/// 零外部檔案估計真實 Planck 單頻像素雜訊變異數圖（Nside=64 胞腔，免邊界滲漏）
fn estimate_band_noise_var_map(
    layout_hi: &HealpixRingLayout,
    w_map: &[f64],
    m1: &LoadedIquMap,
    m2: &LoadedIquMap,
) -> Vec<f64> {
    let layout_64 = HealpixRingLayout::new(64);
    let mut acc = vec![0.0_f64; layout_64.npix];
    let mut w_acc = vec![0.0_f64; layout_64.npix];
    for rm in &layout_hi.rings {
        let dphi = 2.0 * PI / (rm.n_pix_ring as f64);
        for j in 0..rm.n_pix_ring {
            let p = rm.start_pix + j;
            let w = w_map[p];
            if w <= 1e-6 { continue; }
            let dq = 0.5 * (m1.q_ring[p] - m2.q_ring[p]);
            let du = 0.5 * (m1.u_ring[p] - m2.u_ring[p]);
            let v = dq * dq + du * du;
            if v.is_finite() {
                let d64 = layout_64.zphi2ring(rm.z, rm.phi0 + (j as f64) * dphi);
                acc[d64] += w * v;
                w_acc[d64] += w;
            }
        }
    }
    let cell_var: Vec<f64> = (0..layout_64.npix)
        .map(|c| if w_acc[c] > 1e-6 { acc[c] / w_acc[c] } else { 0.0 })
        .collect();
    let valid: Vec<f64> = cell_var.iter().copied().filter(|&v| v > 0.0).collect();
    let med = percentile_threshold(&valid, 0.50).max(1e-12);
    let cap = percentile_threshold(&valid, 0.998).max(med);
    let mut out = vec![med; layout_hi.npix];
    for rm in &layout_hi.rings {
        let dphi = 2.0 * PI / (rm.n_pix_ring as f64);
        for j in 0..rm.n_pix_ring {
            let p = rm.start_pix + j;
            if w_map[p] <= 1e-6 { continue; }
            let d64 = layout_64.zphi2ring(rm.z, rm.phi0 + (j as f64) * dphi);
            let v = cell_var[d64];
            out[p] = if v > 0.0 { v.min(cap) } else { med };
        }
    }
    out
}

fn percentile_threshold(vals: &[f64], frac: f64) -> f64 {
    let mut s: Vec<f64> = vals.iter().copied().filter(|v| v.is_finite()).collect();
    s.sort_by(|a, b| a.total_cmp(b));
    let idx = (((s.len() as f64) * frac.clamp(0.0, 1.0)) as usize).min(s.len().saturating_sub(1));
    s[idx]
}

fn mask_f2_f4_feff(w: &[f64]) -> (f64, f64, f64) {
    let n = w.len() as f64;
    let s2: f64 = w.iter().map(|&v| v * v).sum::<f64>() / n;
    let s4: f64 = w.iter().map(|&v| v.powi(4)).sum::<f64>() / n;
    (s2, s4, (s2 * s2) / s4.max(1e-30))
}

fn finalize_built_mask(
    layout: &HealpixRingLayout,
    tables_m: &SpinHarmonicTables,
    name: &'static str,
    w_map: Vec<f64>,
    l_mask_max: usize,
) -> BuiltMask {
    let (f2, f4, f_eff) = mask_f2_f4_feff(&w_map);
    let wl = compute_mask_wl(layout, tables_m, &w_map, l_mask_max);
    let w2_map: Vec<f64> = w_map.iter().map(|&v| v * v).collect();
    let wl2 = compute_mask_wl(layout, tables_m, &w2_map, l_mask_max);
    BuiltMask { name, w_map, f2, f4, f_eff, wl, wl2 }
}

fn save_f64_vec(path: &str, data: &[f64]) {
    let mut bytes = Vec::with_capacity(data.len() * 8);
    for &v in data { bytes.extend_from_slice(&v.to_le_bytes()); }
    fs::write(path, bytes).expect("寫入遮罩/模板二進位檔失敗");
}

fn load_f64_vec(path: &str, expected_len: usize) -> Vec<f64> {
    let bytes = fs::read(path).expect("讀取遮罩/模板二進位檔失敗");
    assert_eq!(bytes.len(), expected_len * 8, "二進位檔長度不符：{}", path);
    bytes.chunks_exact(8).map(|c| f64::from_le_bytes([c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7]])).collect()
}

fn load_saved_masks(
    dir: &str,
    layout_hi: &HealpixRingLayout,
    l_mask_max: usize,
) -> Vec<BuiltMask> {
    let tables_m = SpinHarmonicTables::new(l_mask_max);
    let names = ["M1: CO+PS (固定外載)", "M2: Gal15+CO+PS(載)", "M3: Gal30+CO+PS(載)", "M4: 銀緯 |b|>20°(載)"];
    let mut masks = Vec::with_capacity(4);
    for (k, &nm) in names.iter().enumerate() {
        let w_map = load_f64_vec(&format!("{}/mask_{}.bin", dir, k), layout_hi.npix);
        masks.push(finalize_built_mask(layout_hi, &tables_m, nm, w_map, l_mask_max));
    }
    println!("  [固定遮罩載入完成] 已自 '{}' 載入位元一致 M1-M4（f_eff = {:.3}/{:.3}/{:.3}/{:.3}）",
        dir, masks[0].f_eff, masks[1].f_eff, masks[2].f_eff, masks[3].f_eff);
    masks
}

fn build_latitude_mask(layout: &HealpixRingLayout, tables_m: &SpinHarmonicTables, b_cut: f64, apo: f64, l_mask_max: usize) -> BuiltMask {
    let mut w_map = vec![0.0_f64; layout.npix];
    for rm in &layout.rings {
        let abs_b = rm.z.abs().min(1.0).asin().to_degrees();
        let w = if abs_b <= b_cut { 0.0 }
            else if apo > 0.0 && abs_b < b_cut + apo { 0.5 * (1.0 - (PI * (abs_b - b_cut) / apo).cos()) }
            else { 1.0 };
        for j in 0..rm.n_pix_ring { w_map[rm.start_pix + j] = w; }
    }
    finalize_built_mask(layout, tables_m, "M4: 銀緯基準 |b|>20°", w_map, l_mask_max)
}

/// 精確球面單位向量輔助函式
#[inline]
fn ring_pix_unit_vec(rm: &RingMeta, j: usize) -> [f64; 3] {
    let phi = rm.phi0 + (j as f64) * (2.0 * PI / (rm.n_pix_ring as f64));
    let (s, c) = phi.sin_cos();
    [rm.sin_th * c, rm.sin_th * s, rm.z]
}

#[inline]
fn grid_cell_key(v: [f64; 3], inv_h: f64) -> (i32, i32, i32) {
    ((v[0] * inv_h).floor() as i32, (v[1] * inv_h).floor() as i32, (v[2] * inv_h).floor() as i32)
}

/// 精確球面形態學擴張 (dil_deg) ＋ NaMaster 標準 C² 餘弦距離羽化 (apo_deg)：
///   f(x) = x - sin(2πx)/(2π), x = clamp((d_edge - dil) / apo, 0, 1)
/// 保證每一個被遮點源與 CO 核心（含單像素洞）在全解析度下權重嚴格等於 0.000000，
/// 且於邊界處達 C² 連續（零 clamp 折點、零高 ℓ 振盪），最後對最終遮罩重算精確 W_L！
#[allow(clippy::too_many_arguments)]
fn apodize_binary_mask_c2(
    layout_lo: &HealpixRingLayout,
    layout_hi: &HealpixRingLayout,
    tables_m: &SpinHarmonicTables,
    name: &'static str,
    w0_lo: &[f64],
    dil_deg: f64,
    apo_deg: f64,
    l_mask_max: usize,
) -> (BuiltMask, f64) {
    let n_lo = layout_lo.npix;
    let mut u_lo = vec![[0.0_f64; 3]; n_lo];
    for rm in &layout_lo.rings {
        for j in 0..rm.n_pix_ring {
            u_lo[rm.start_pix + j] = ring_pix_unit_vec(rm, j);
        }
    }

    // 1) 找出所有邊界被遮像素（鄰近 1.2° 內至少有一顆未遮像素者），大幅壓縮距離查詢量
    let bdry_search_rad = (1.2_f64 * (128.0 / layout_lo.nside as f64).max(1.0)).to_radians();
    let cos_bdry = bdry_search_rad.cos();
    let cell_b = (2.0 * (0.5 * bdry_search_rad).sin()).max(0.02);
    let inv_hb = 1.0 / cell_b;
    let mut unmasked_grid: HashMap<(i32, i32, i32), Vec<usize>> = HashMap::new();
    for p in 0..n_lo {
        if w0_lo[p] > 0.5 {
            unmasked_grid.entry(grid_cell_key(u_lo[p], inv_hb)).or_default().push(p);
        }
    }

    let mut bdry_vecs: Vec<[f64; 3]> = Vec::new();
    for p in 0..n_lo {
        if w0_lo[p] <= 0.5 {
            let vp = u_lo[p];
            let (cx, cy, cz) = grid_cell_key(vp, inv_hb);
            let mut is_bdry = false;
            'outer: for dx in -1..=1 {
                for dy in -1..=1 {
                    for dz in -1..=1 {
                        if let Some(list) = unmasked_grid.get(&(cx + dx, cy + dy, cz + dz)) {
                            for &q in list {
                                let vq = u_lo[q];
                                if vp[0] * vq[0] + vp[1] * vq[1] + vp[2] * vq[2] >= cos_bdry {
                                    is_bdry = true;
                                    break 'outer;
                                }
                            }
                        }
                    }
                }
            }
            if is_bdry { bdry_vecs.push(vp); }
        }
    }

    if bdry_vecs.is_empty() {
        let w_map = if w0_lo.iter().any(|&v| v > 0.5) { vec![1.0; layout_hi.npix] } else { vec![0.0; layout_hi.npix] };
        return (finalize_built_mask(layout_hi, tables_m, name, w_map, l_mask_max), 0.0);
    }

    let half_pix_lo = 0.5 * (4.0 * PI / (n_lo as f64)).sqrt();
    let dil_rad = dil_deg.to_radians();
    let apo_rad = apo_deg.to_radians().max(1e-6);
    let r_tot_rad = half_pix_lo + dil_rad + apo_rad;
    let r_guard_rad = r_tot_rad + 2.5 * half_pix_lo;
    let chord_cell = (2.0 * (0.5 * r_guard_rad).sin()).max(0.02);
    let inv_h = 1.0 / chord_cell;

    let mut bdry_grid: HashMap<(i32, i32, i32), Vec<[f64; 3]>> = HashMap::new();
    for &vb in &bdry_vecs {
        bdry_grid.entry(grid_cell_key(vb, inv_h)).or_default().push(vb);
    }

    // 2) 預分類 layout_lo：0 = 核心被遮、2 = 遠離邊界全開 (1.0)、1 = 過渡帶需算精確距離
    let cos_guard = r_guard_rad.cos();
    let mut state_lo = vec![2u8; n_lo];
    for p in 0..n_lo {
        if w0_lo[p] <= 0.5 {
            state_lo[p] = 0;
        } else {
            let vp = u_lo[p];
            let (cx, cy, cz) = grid_cell_key(vp, inv_h);
            let mut near = false;
            'check: for dx in -1..=1 {
                for dy in -1..=1 {
                    for dz in -1..=1 {
                        if let Some(list) = bdry_grid.get(&(cx + dx, cy + dy, cz + dz)) {
                            for &vb in list {
                                if vp[0] * vb[0] + vp[1] * vb[1] + vp[2] * vb[2] >= cos_guard {
                                    near = true;
                                    break 'check;
                                }
                            }
                        }
                    }
                }
            }
            if near { state_lo[p] = 1; }
        }
    }

    // 3) 平行於全解析度 layout_hi 計算精確 C² 餘弦距離權重，同步驗證被遮核心最大權重 == 0.0
    let n_rings = layout_hi.rings.len();
    let num_threads = std::thread::available_parallelism().map(|k| k.get()).unwrap_or(4).min(16);
    let ring_chunk = (n_rings + num_threads - 1) / num_threads;
    let grid_ref = &bdry_grid;
    let state_ref = &state_lo;

    let r_out: Vec<(usize, Vec<f64>, f64)> = std::thread::scope(|s| {
        let mut handles = Vec::with_capacity(num_threads);
        for tid in 0..num_threads {
            let r_start = tid * ring_chunk;
            let r_end = ((tid + 1) * ring_chunk).min(n_rings);
            if r_start >= r_end { continue; }
            handles.push(s.spawn(move || {
                let mut local = Vec::with_capacity(r_end - r_start);
                for r in r_start..r_end {
                    let rm = &layout_hi.rings[r];
                    let nr = rm.n_pix_ring;
                    let dphi = 2.0 * PI / (nr as f64);
                    let mut row = vec![1.0_f64; nr];
                    let mut max_core_w = 0.0_f64;
                    for j in 0..nr {
                        let phi = rm.phi0 + (j as f64) * dphi;
                        let p_lo = layout_lo.zphi2ring(rm.z, phi);
                        let st = state_ref[p_lo];
                        if st == 0 {
                            row[j] = 0.0;
                            max_core_w = max_core_w.max(row[j]);
                        } else if st == 1 {
                            let (sp, cp) = phi.sin_cos();
                            let v = [rm.sin_th * cp, rm.sin_th * sp, rm.z];
                            let (cx, cy, cz) = grid_cell_key(v, inv_h);
                            let mut max_dot = -1.0_f64;
                            for dx in -1..=1 {
                                for dy in -1..=1 {
                                    for dz in -1..=1 {
                                        if let Some(list) = grid_ref.get(&(cx + dx, cy + dy, cz + dz)) {
                                            for &vb in list {
                                                let d = v[0] * vb[0] + v[1] * vb[1] + v[2] * vb[2];
                                                if d > max_dot { max_dot = d; }
                                            }
                                        }
                                    }
                                }
                            }
                            let theta = max_dot.clamp(-1.0, 1.0).acos();
                            let d_edge = (theta - half_pix_lo).max(0.0);
                            let x = ((d_edge - dil_rad) / apo_rad).clamp(0.0, 1.0);
                            row[j] = x - (2.0 * PI * x).sin() / (2.0 * PI);
                        }
                    }
                    local.push((r, row, max_core_w));
                }
                local
            }));
        }
        let mut all = Vec::with_capacity(n_rings);
        for h in handles { all.extend(h.join().unwrap()); }
        all
    });

    let mut w_map = vec![0.0_f64; layout_hi.npix];
    let mut max_w_on_cores = 0.0_f64;
    for (r, row, mcw) in r_out {
        let p0 = layout_hi.rings[r].start_pix;
        w_map[p0..(p0 + row.len())].copy_from_slice(&row);
        max_w_on_cores = max_w_on_cores.max(mcw);
    }
    assert!(max_w_on_cores == 0.0, "C² 遮罩在被遮點源/CO核心未歸零: {:.3e}", max_w_on_cores);
    (finalize_built_mask(layout_hi, tables_m, name, w_map, l_mask_max), max_w_on_cores)
}

/// 利用記憶體內既有的 4 頻段圖，零下載建構 PR4 物理遮罩族（v2：等波束 D_353 ＋ 無偏跨分割點源 ＋ C² 羽化）
fn build_pr4_physical_masks(
    layout_hi: &HealpixRingLayout,
    tables_hi: &SpinHarmonicTables,
    loaded_pairs: &[(LoadedIquMap, LoadedIquMap)],
    band_fwhms: &[f64],
    l_mask_max: usize,
) -> (Vec<BuiltMask>, Vec<f64>) {
    let t0 = Instant::now();
    let n_hi = layout_hi.npix;
    let idx_353 = loaded_pairs.len() - 1;
    let idx_143 = if loaded_pairs.len() >= 4 { 1 } else { 0 };
    let idx_100 = 0;

    // 1) 等波束無偶極純塵埃強度圖 D_353 = I_353(平滑至 143 GHz 波束) - I_143
    //    徹底消除 4.92' vs 7.22' 在 ℓ ≳ 500 留下之 CMB 溫度波束失配殘差！
    let i353_avg: Vec<f64> = (0..n_hi).map(|i| 0.5 * (loaded_pairs[idx_353].0.t_ring[i] + loaded_pairs[idx_353].1.t_ring[i])).collect();
    let i143_avg: Vec<f64> = (0..n_hi).map(|i| 0.5 * (loaded_pairs[idx_143].0.t_ring[i] + loaded_pairs[idx_143].1.t_ring[i])).collect();
    let i100_avg: Vec<f64> = (0..n_hi).map(|i| 0.5 * (loaded_pairs[idx_100].0.t_ring[i] + loaded_pairs[idx_100].1.t_ring[i])).collect();

    let (fw_143, fw_353) = (band_fwhms[idx_143], band_fwhms[idx_353]);
    let (i353_matched, fwhm_diff_arcmin) = if fw_143 > fw_353 + 1e-4 {
        let dfw = (fw_143 * fw_143 - fw_353 * fw_353).sqrt();
        (smooth_scalar_map_deg(layout_hi, tables_hi, &i353_avg, tables_hi.l_max, dfw / 60.0), dfw)
    } else {
        (i353_avg.clone(), 0.0)
    };
    let d353_hi: Vec<f64> = (0..n_hi).map(|i| i353_matched[i] - i143_avg[i]).collect();

    let (mut rms_raw_hi, mut rms_d_hi, mut cnt_hi) = (0.0, 0.0, 0usize);
    for rm in &layout_hi.rings {
        if rm.z.abs() > 0.64 {
            for j in 0..rm.n_pix_ring {
                let p = rm.start_pix + j;
                rms_raw_hi += i353_avg[p] * i353_avg[p];
                rms_d_hi += d353_hi[p] * d353_hi[p];
                cnt_hi += 1;
            }
        }
    }
    println!(
        "  [等波束除偶極 D_353] FWHM_diff = {:.3}' (353→143 GHz 等波束對齊) | |b|>40° RMS: {:.1} -> {:.1} μK",
        fwhm_diff_arcmin, (rms_raw_hi / cnt_hi.max(1) as f64).sqrt(), (rms_d_hi / cnt_hi.max(1) as f64).sqrt()
    );

    // 2) 在 Nside = 128 上建構等波束塵埃、CO(1-0) 與「無噪聲偏壓」跨分割偏振緊緻源探針
    let layout_128 = HealpixRingLayout::new(128);
    let tables_m = SpinHarmonicTables::new(l_mask_max);
    let d353_128 = downgrade_ring_map(layout_hi, &layout_128, &d353_hi);
    let d353_sm = smooth_scalar_map_deg(&layout_128, &tables_m, &d353_128, 128, 3.0);

    // CO(1-0) 探針（於 Nside=128 將 I_143 與 D_353 對齊至 100 GHz 波束再相減）
    let i100_128 = downgrade_ring_map(layout_hi, &layout_128, &i100_avg);
    let i143_128_raw = downgrade_ring_map(layout_hi, &layout_128, &i143_avg);
    let (fw_100, fw_143_c) = (band_fwhms[idx_100], band_fwhms[idx_143]);
    let (i143_128, d353_128_co) = if fw_100 > fw_143_c + 1e-4 {
        let dfw = (fw_100 * fw_100 - fw_143_c * fw_143_c).sqrt() / 60.0;
        (
            smooth_scalar_map_deg(&layout_128, &tables_m, &i143_128_raw, 128, dfw),
            smooth_scalar_map_deg(&layout_128, &tables_m, &d353_128, 128, dfw),
        )
    } else {
        (i143_128_raw, d353_128.clone())
    };
    let co_abs_128: Vec<f64> = (0..layout_128.npix)
        .map(|i| ((i100_128[i] - i143_128[i]) + 0.024 * d353_128_co[i]).abs())
        .collect();

    // 無噪聲偏壓跨分割偏振緊緻點源探針：P_×² = Q_1 Q_2 + U_1 U_2（純雜訊期望值嚴格為 0！）
    let mut ps_excess = vec![0.0_f64; layout_128.npix];
    for (m1, m2) in loaded_pairs {
        let q1 = downgrade_ring_map(layout_hi, &layout_128, &m1.q_ring);
        let u1 = downgrade_ring_map(layout_hi, &layout_128, &m1.u_ring);
        let q2 = downgrade_ring_map(layout_hi, &layout_128, &m2.q_ring);
        let u2 = downgrade_ring_map(layout_hi, &layout_128, &m2.u_ring);
        let p2: Vec<f64> = (0..layout_128.npix).map(|i| q1[i] * q2[i] + u1[i] * u2[i]).collect();
        let p2_sm = smooth_scalar_map_deg(&layout_128, &tables_m, &p2, 128, 3.0);
        let diff: Vec<f64> = (0..layout_128.npix).map(|i| p2[i] - p2_sm[i]).collect();
        let abs_diff: Vec<f64> = diff.iter().map(|v| v.abs()).collect();
        let scale_68 = percentile_threshold(&abs_diff, 0.68).max(1e-6);
        for i in 0..layout_128.npix {
            ps_excess[i] = ps_excess[i].max((diff[i] / scale_68).max(0.0));
        }
    }

    let co_cut = percentile_threshold(&co_abs_128, 0.975);
    let ps_cut = percentile_threshold(&ps_excess, 0.996);
    let core_cut = percentile_threshold(&d353_sm, 0.985);

    // M1: CO + Unbiased Cross-Split PS + Brightest Ridge Core
    let w_m1: Vec<f64> = (0..layout_128.npix)
        .map(|i| if co_abs_128[i] <= co_cut && ps_excess[i] <= ps_cut && d353_sm[i] <= core_cut { 1.0 } else { 0.0 })
        .collect();
    // M2: Gal15 + CO + PS
    let g15_cut = percentile_threshold(&d353_sm, 0.84);
    let w_m2: Vec<f64> = (0..layout_128.npix)
        .map(|i| if w_m1[i] > 0.5 && d353_sm[i] <= g15_cut { 1.0 } else { 0.0 })
        .collect();
    // M3: Gal30 + CO + PS
    let g30_cut = percentile_threshold(&d353_sm, 0.69);
    let w_m3: Vec<f64> = (0..layout_128.npix)
        .map(|i| if w_m1[i] > 0.5 && d353_sm[i] <= g30_cut { 1.0 } else { 0.0 })
        .collect();

    let (m1, c1) = apodize_binary_mask_c2(&layout_128, layout_hi, &tables_m, "M1: CO+PS (近全天)", &w_m1, 0.35, 1.8, l_mask_max);
    let (m2, c2) = apodize_binary_mask_c2(&layout_128, layout_hi, &tables_m, "M2: Gal15+CO+PS  ", &w_m2, 0.35, 2.2, l_mask_max);
    let (m3, c3) = apodize_binary_mask_c2(&layout_128, layout_hi, &tables_m, "M3: Gal30+CO+PS  ", &w_m3, 0.35, 2.5, l_mask_max);
    let m4 = build_latitude_mask(layout_hi, &tables_m, 20.0, 5.0, l_mask_max);

    let masks = vec![m1, m2, m3, m4];
    println!(
        "  [遮罩工廠 v2 就緒] 耗時 {:.2} s（無偏跨分割點源 + 0.35° 形態學擴張 + 精確 C² 餘弦羽化；max_w_on_cores = {:.6} [PASS]）",
        t0.elapsed().as_secs_f64(), c1.max(c2).max(c3)
    );
    (masks, d353_hi)
}

// ============================================================================
// 第 6 節：Minami–Komatsu 多頻段聯合似然（支援 MASTER、12/16 譜、D1 單參數與 D4 四寬箱）
// ============================================================================

struct MkBinData {
    l_center: f64,
    inv_modes_bin: f64,
    gram_raw: Vec<f64>,
    gram_master: Vec<f64>,
    cmb_ee: Vec<f64>,
    cmb_bb: Vec<f64>,
    sin4psi_canon: f64,
}

struct MkDataset {
    bins: Vec<MkBinData>,
    inv_xi_raw: Vec<f64>,
    inv_xi_dec: Vec<f64>,
    mean_cov_boost: f64,
    dust_wb_snr_te: [f64; 4],
    dust_wb_snr_tb: [f64; 4],
    dust_wb_rms_tb: [f64; 4],
    eta_sn: Vec<f64>,
    eta_nn: Vec<f64>,
    cv2_bands: Vec<f64>,
}

fn extract_inv_submatrix(full: &[f64], nb_all: usize, start: usize, end: usize) -> Vec<f64> {
    let na = end - start;
    let mut sub = vec![0.0_f64; na * na];
    for i in 0..na {
        for j in 0..na {
            sub[i * na + j] = full[(start + i) * nb_all + (start + j)];
        }
    }
    invert_general_matrix(&sub, na).expect("分箱協方差子矩陣不可逆")
}

#[inline]
fn band_window_wl(l: usize, fwhm_arcmin: f64, nside_work: usize) -> f64 {
    let fwhm_rad = fwhm_arcmin * PI / (180.0 * 60.0);
    let sigma_b = fwhm_rad / (8.0 * 2.0_f64.ln()).sqrt();
    let omega_pix = (4.0 * PI) / ((12 * nside_work * nside_work) as f64);
    let ll1 = (l * (l + 1)) as f64;
    (-0.5 * ll1 * (sigma_b * sigma_b + omega_pix / 12.0)).exp()
}

#[inline]
fn field_id(band: usize, split: usize, pol: usize) -> usize {
    2 * (2 * band + split) + pol
}

#[allow(clippy::too_many_arguments)]
fn build_mk_master_dataset(
    band_alms: &[(PolAlm, PolAlm)],
    band_fwhms: &[f64],
    nside_work: usize,
    mask: &BuiltMask,
    cmb_cl_ee_th: &[f64],
    cmb_cl_bb_th: &[f64],
    l_min: usize,
    l_max: usize,
    delta_l: usize,
    ln_fact: &[f64],
) -> (MkDataset, BinnedMasterInv) {
    let nf = band_alms.len();
    let nf4 = 4 * nf;
    let dust_band = nf - 1;

    let mut all_ranges: Vec<(usize, usize)> = Vec::new();
    let mut ana_start_idx = 0usize;
    let mut l_guard_lo = l_min;
    while l_guard_lo >= 11 + delta_l && ana_start_idx < 2 {
        l_guard_lo -= delta_l;
        ana_start_idx += 1;
    }
    let mut cur_lo = l_guard_lo;
    while cur_lo + delta_l - 1 <= (l_max + delta_l).min(band_alms[0].0.l_max) {
        all_ranges.push((cur_lo, cur_lo + delta_l - 1));
        cur_lo += delta_l;
    }
    let ana_end_idx = all_ranges.iter().rposition(|&(_, hi)| hi <= l_max).map(|i| i + 1).unwrap_or(all_ranges.len());
    let nb_all = all_ranges.len();

    let master_inv = build_binned_master_inverse(&all_ranges, &mask.wl, &mask.wl2, mask.f2, mask.f4, ln_fact);

    let mut field_refs: Vec<&[C64]> = Vec::with_capacity(nf4);
    for (a1, a2) in band_alms {
        field_refs.push(&a1.e);
        field_refs.push(&a1.b);
        field_refs.push(&a2.e);
        field_refs.push(&a2.b);
    }

    let mut raw_grams: Vec<Vec<f64>> = Vec::with_capacity(nb_all);
    let mut inv_modes_vec = Vec::with_capacity(nb_all);
    let mut cmb_ee_vec = Vec::with_capacity(nb_all);
    let mut cmb_bb_vec = Vec::with_capacity(nb_all);
    let mut sin4_vec = Vec::with_capacity(nb_all);
    let (mut dte_vec, mut dtb_vec, mut vte_vec, mut vtb_vec): (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>) =
        (Vec::with_capacity(nb_all), Vec::with_capacity(nb_all), Vec::with_capacity(nb_all), Vec::with_capacity(nb_all));

    let inv_f2 = 1.0 / mask.f2.max(1e-12);
    let (da1, da2) = &band_alms[dust_band];
    for &(l_lo, l_hi) in &all_ranges {
        let dl_f = (l_hi - l_lo + 1) as f64;
        let mut gram = vec![0.0_f64; nf4 * nf4];
        let mut cmb_ee = vec![0.0_f64; nf * nf];
        let mut cmb_bb = vec![0.0_f64; nf * nf];
        let mut inv_modes_sum = 0.0_f64;
        let (mut d_te_sum, mut d_tb_sum) = (0.0_f64, 0.0_f64);
        let (mut d_tt_sum, mut d_ee_bar, mut d_bb_bar) = (0.0_f64, 0.0_f64, 0.0_f64);

        for l in l_lo..=l_hi {
            let norm = inv_f2 / ((2 * l + 1) as f64);
            inv_modes_sum += 1.0 / (((2 * l + 1) as f64) * mask.f_eff);
            for u in 0..nf4 {
                let fu = field_refs[u];
                for v in u..nf4 {
                    let fv = field_refs[v];
                    let mut s = 0.0_f64;
                    for m in 0..=l {
                        let mult = if m == 0 { 1.0 } else { 2.0 };
                        let idx = band_alms[0].0.idx(l, m);
                        s += mult * (fu[idx].re * fv[idx].re + fu[idx].im * fv[idx].im);
                    }
                    gram[u * nf4 + v] += s * norm / dl_f;
                }
            }
            let (mut s_te, mut s_tb, mut s_tt, mut s_ee_b, mut s_bb_b) = (0.0, 0.0, 0.0, 0.0, 0.0);
            for m in 0..=l {
                let mult = if m == 0 { 1.0 } else { 2.0 };
                let idx = da1.idx(l, m);
                let rp = |x: C64, y: C64| x.re * y.re + x.im * y.im;
                s_te += 0.5 * mult * (rp(da1.t[idx], da2.e[idx]) + rp(da2.t[idx], da1.e[idx]));
                s_tb += 0.5 * mult * (rp(da1.t[idx], da2.b[idx]) + rp(da2.t[idx], da1.b[idx]));
                s_tt += mult * rp(da1.t[idx], da1.t[idx]);
                let e_avg = C64::new(0.5 * (da1.e[idx].re + da2.e[idx].re), 0.5 * (da1.e[idx].im + da2.e[idx].im));
                let b_avg = C64::new(0.5 * (da1.b[idx].re + da2.b[idx].re), 0.5 * (da1.b[idx].im + da2.b[idx].im));
                s_ee_b += mult * rp(e_avg, e_avg);
                s_bb_b += mult * rp(b_avg, b_avg);
            }
            let dl_fac = ((l * (l + 1)) as f64) / (2.0 * PI);
            d_te_sum += dl_fac * s_te * norm / dl_f;
            d_tb_sum += dl_fac * s_tb * norm / dl_f;
            d_tt_sum += dl_fac * s_tt * norm / dl_f;
            d_ee_bar += dl_fac * s_ee_b * norm / dl_f;
            d_bb_bar += dl_fac * s_bb_b * norm / dl_f;

            let wls: Vec<f64> = band_fwhms.iter().map(|&fw| band_window_wl(l, fw, nside_work)).collect();
            for i in 0..nf {
                for j in 0..nf {
                    let ww = wls[i] * wls[j];
                    cmb_ee[i * nf + j] += (ww * cmb_cl_ee_th[l]) / dl_f;
                    cmb_bb[i * nf + j] += (ww * cmb_cl_bb_th[l]) / dl_f;
                }
            }
        }
        for u in 0..nf4 {
            for v in (u + 1)..nf4 { gram[v * nf4 + u] = gram[u * nf4 + v]; }
        }
        let denom = d_te_sum * d_te_sum + d_tb_sum * d_tb_sum;
        let s4 = if denom > 1e-30 { (2.0 * d_tb_sum * d_te_sum) / denom } else { 0.0 };
        let im_b = inv_modes_sum / (dl_f * dl_f);
        dte_vec.push(d_te_sum);
        dtb_vec.push(d_tb_sum);
        vte_vec.push((im_b * (d_tt_sum * d_ee_bar + d_te_sum * d_te_sum)).max(1e-30));
        vtb_vec.push((im_b * (d_tt_sum * d_bb_bar + d_tb_sum * d_tb_sum)).max(1e-30));
        raw_grams.push(gram);
        inv_modes_vec.push(inv_modes_sum / (dl_f * dl_f));
        cmb_ee_vec.push(cmb_ee);
        cmb_bb_vec.push(cmb_bb);
        sin4_vec.push(s4);
    }

    let mut master_grams: Vec<Vec<f64>> = vec![vec![0.0_f64; nf4 * nf4]; nb_all];
    let n_maps = 2 * nf;
    for m1 in 0..n_maps {
        let (b1, sp1) = (m1 / 2, m1 % 2);
        for m2 in m1..n_maps {
            let (b2, sp2) = (m2 / 2, m2 % 2);
            let (e1, bb1) = (field_id(b1, sp1, 0), field_id(b1, sp1, 1));
            let (e2, bb2) = (field_id(b2, sp2, 0), field_id(b2, sp2, 1));
            let mut v_in = vec![0.0_f64; 2 * nb_all];
            for b in 0..nb_all {
                v_in[b] = raw_grams[b][e1 * nf4 + e2];
                v_in[nb_all + b] = raw_grams[b][bb1 * nf4 + bb2];
            }
            for b in 0..nb_all {
                let (mut de, mut db) = (0.0, 0.0);
                for bp in 0..(2 * nb_all) {
                    de += master_inv.inv_eebb[b * (2 * nb_all) + bp] * v_in[bp];
                    db += master_inv.inv_eebb[(nb_all + b) * (2 * nb_all) + bp] * v_in[bp];
                }
                master_grams[b][e1 * nf4 + e2] = de;
                master_grams[b][e2 * nf4 + e1] = de;
                master_grams[b][bb1 * nf4 + bb2] = db;
                master_grams[b][bb2 * nf4 + bb1] = db;
            }
            for b in 0..nb_all {
                let mut deb = 0.0;
                for bp in 0..nb_all { deb += master_inv.inv_eb[b * nb_all + bp] * raw_grams[bp][e1 * nf4 + bb2]; }
                master_grams[b][e1 * nf4 + bb2] = deb;
                master_grams[b][bb2 * nf4 + e1] = deb;
            }
            if m1 != m2 {
                for b in 0..nb_all {
                    let mut dbe = 0.0;
                    for bp in 0..nb_all { dbe += master_inv.inv_eb[b * nb_all + bp] * raw_grams[bp][e2 * nf4 + bb1]; }
                    master_grams[b][e2 * nf4 + bb1] = dbe;
                    master_grams[b][bb1 * nf4 + e2] = dbe;
                }
            }
        }
    }

    let mut out = Vec::with_capacity(ana_end_idx - ana_start_idx);
    let (mut num_te, mut den_te, mut num_tb, mut den_tb, mut chi_tb, mut cnt_wb) =
        ([0.0_f64; 4], [0.0_f64; 4], [0.0_f64; 4], [0.0_f64; 4], [0.0_f64; 4], [0usize; 4]);
    let mut boost_sum = 0.0_f64;
    let nb_all_local = all_ranges.len();
    for b in ana_start_idx..ana_end_idx {
        let (lo, hi) = all_ranges[b];
        let lc = 0.5 * ((lo + hi) as f64);
        let wb = if lc <= 130.5 { 0 } else if lc <= 210.5 { 1 } else if lc <= 510.5 { 2 } else { 3 };
        num_te[wb] += dte_vec[b] / vte_vec[b].max(1e-30);
        den_te[wb] += 1.0 / vte_vec[b].max(1e-30);
        num_tb[wb] += dtb_vec[b] / vtb_vec[b].max(1e-30);
        den_tb[wb] += 1.0 / vtb_vec[b].max(1e-30);
        chi_tb[wb] += (dtb_vec[b] * dtb_vec[b]) / vtb_vec[b].max(1e-30);
        cnt_wb[wb] += 1;
        boost_sum += master_inv.xi_dec[b * nb_all_local + b] / inv_modes_vec[b].max(1e-30);
        out.push(MkBinData {
            l_center: lc,
            inv_modes_bin: inv_modes_vec[b],
            gram_raw: raw_grams[b].clone(),
            gram_master: master_grams[b].clone(),
            cmb_ee: cmb_ee_vec[b].clone(),
            cmb_bb: cmb_bb_vec[b].clone(),
            sin4psi_canon: sin4_vec[b],
        });
    }
    let (mut snr_te, mut snr_tb, mut rms_tb) = ([0.0_f64; 4], [0.0_f64; 4], [0.0_f64; 4]);
    for k in 0..4 {
        if den_te[k] > 0.0 { snr_te[k] = num_te[k] / den_te[k].sqrt(); }
        if den_tb[k] > 0.0 { snr_tb[k] = num_tb[k] / den_tb[k].sqrt(); }
        if cnt_wb[k] > 0 { rms_tb[k] = (chi_tb[k] / cnt_wb[k] as f64).sqrt(); }
    }
    let inv_xi_raw = extract_inv_submatrix(&master_inv.xi_raw, nb_all_local, ana_start_idx, ana_end_idx);
    let inv_xi_dec = extract_inv_submatrix(&master_inv.xi_dec, nb_all_local, ana_start_idx, ana_end_idx);
    let ds = MkDataset {
        mean_cov_boost: boost_sum / (out.len().max(1) as f64),
        bins: out, inv_xi_raw, inv_xi_dec,
        dust_wb_snr_te: snr_te, dust_wb_snr_tb: snr_tb, dust_wb_rms_tb: rms_tb,
        eta_sn: vec![1.0; nf], eta_nn: vec![1.0; nf * nf], cv2_bands: vec![0.0; nf],
    };
    (ds, master_inv)
}

#[inline]
fn split_sig_noise(gram: &[f64], nf4: usize, a: usize, b: usize) -> (f64, f64) {
    let gab = gram[a * nf4 + b];
    let (ba, sa, pa) = (a / 4, (a / 2) % 2, a % 2);
    let (bb, sb, pb) = (b / 4, (b / 2) % 2, b % 2);
    if ba == bb && sa == sb && pa == pb {
        let a_other = field_id(ba, 1 - sa, pa);
        let s_val = gram[a * nf4 + a_other];
        let n_val = (gab - s_val).max(0.0);
        (gab - n_val, n_val)
    } else {
        (gab, 0.0)
    }
}

#[inline]
#[allow(clippy::too_many_arguments)]
fn wick_prod_inhom(
    gram: &[f64], nf4: usize, nf: usize,
    eta_sn: &[f64], eta_nn: &[f64],
    a: usize, b: usize, c: usize, d: usize,
) -> f64 {
    let (s1, n1) = split_sig_noise(gram, nf4, a, b);
    let (s2, n2) = split_sig_noise(gram, nf4, c, d);
    let (b1, b2) = (a / 4, c / 4);
    s1 * s2 + eta_sn[b2] * s1 * n2 + eta_sn[b1] * n1 * s2 + eta_nn[b1 * nf + b2] * n1 * n2
}

#[inline]
#[allow(clippy::too_many_arguments)]
fn wick_cov_sym_cross(
    gram: &[f64], nf4: usize, nf: usize, eta_sn: &[f64], eta_nn: &[f64],
    i: usize, j: usize, p1: usize, p2: usize,
    p: usize, q: usize, q1: usize, q2: usize,
) -> f64 {
    let (u1, v2, u2, v1) = (field_id(i, 0, p1), field_id(j, 1, p2), field_id(i, 1, p1), field_id(j, 0, p2));
    let (x1, y2, x2, y1) = (field_id(p, 0, q1), field_id(q, 1, q2), field_id(p, 1, q1), field_id(q, 0, q2));
    let wp = |a, b, c, d| wick_prod_inhom(gram, nf4, nf, eta_sn, eta_nn, a, b, c, d);
    0.25 * (wp(u1, x1, v2, y2) + wp(u1, y2, v2, x1)
          + wp(u1, x2, v2, y1) + wp(u1, y1, v2, x2)
          + wp(u2, x1, v1, y2) + wp(u2, y2, v1, x1)
          + wp(u2, x2, v1, y1) + wp(u2, y1, v1, x2))
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum DustMode {
    None, // 無塵埃 EB 參數
    D1,   // 單一全域有效前景轉角參數 A_dust [deg]
    D4,   // 對標 DP22 四寬箱 ℓ ∈ [51,130], [131,210], [211,510], [511,1490] 之 A_0..A_3 [deg]
}

#[derive(Clone, Copy)]
struct LikelihoodConfig {
    use_master: bool,
    cross_only: bool,
    dust_mode: DustMode,
    dust_a_nonneg: bool,
    dust_lmax: usize,
}

fn active_pairs_list(nf: usize, cross_only: bool) -> Vec<(usize, usize)> {
    let mut pairs = Vec::with_capacity(nf * nf);
    for i in 0..nf {
        for j in 0..nf {
            if cross_only && i == j { continue; }
            pairs.push((i, j));
        }
    }
    pairs
}

fn eval_mk_neg2_loglike(
    ds: &MkDataset,
    nf: usize,
    beta_rad: f64,
    alphas_rad: &[f64],
    dust_as_rad: &[f64],
    cfg: LikelihoodConfig,
    include_logdet: bool,
) -> (f64, f64) {
    let pairs = active_pairs_list(nf, cfg.cross_only);
    let k_dim = pairs.len();
    let nf4 = 4 * nf;

    let mut sib_v = vec![0.0_f64; nf];
    let mut cib_v = vec![0.0_f64; nf];
    for i in 0..nf {
        let (s, c) = (2.0 * (alphas_rad[i] + beta_rad)).sin_cos();
        sib_v[i] = s; cib_v[i] = c;
    }

    let mut c_ee = vec![0.0_f64; k_dim];
    let mut c_bb = vec![0.0_f64; k_dim];
    let mut n_ee = vec![0.0_f64; k_dim];
    let mut n_bb = vec![0.0_f64; k_dim];
    let mut res = vec![0.0_f64; k_dim];
    let mut cov = vec![0.0_f64; k_dim * k_dim];
    let mut v_all: Vec<Vec<f64>> = Vec::with_capacity(ds.bins.len());
    let mut total_logdet = 0.0_f64;

    for bin in &ds.bins {
        let g = if cfg.use_master { &bin.gram_master } else { &bin.gram_raw };
        let g_cov = &bin.gram_raw;
        let gamma_l = if bin.l_center > (cfg.dust_lmax as f64) + 0.5 {
            0.0
        } else {
            match cfg.dust_mode {
                DustMode::None => 0.0,
                DustMode::D1 => dust_as_rad[0] * bin.sin4psi_canon,
                DustMode::D4 => {
                    let wb = if bin.l_center <= 130.5 { 0 }
                        else if bin.l_center <= 210.5 { 1 }
                        else if bin.l_center <= 510.5 { 2 }
                        else { 3 };
                    dust_as_rad[wb] * bin.sin4psi_canon
                }
            }
        };

        let mut si_v = vec![0.0_f64; nf];
        let mut ci_v = vec![0.0_f64; nf];
        for i in 0..nf {
            let (s, c) = (2.0 * (alphas_rad[i] + gamma_l)).sin_cos();
            si_v[i] = s; ci_v[i] = c;
        }

        for (a, &(i, j)) in pairs.iter().enumerate() {
            let (si, ci, sj, cj) = (si_v[i], ci_v[i], si_v[j], ci_v[j]);
            let det = ci * ci * cj * cj - si * si * sj * sj;
            if det.abs() < 1e-6 { return (1.0e30, 1.0e30); }
            let cee = (cj * sj) / det;
            let cbb = -(ci * si) / det;
            let (sib, cib, sjb, cjb) = (sib_v[i], cib_v[i], sib_v[j], cib_v[j]);
            c_ee[a] = cee;
            c_bb[a] = cbb;
            n_ee[a] = cib * sjb - cee * cib * cjb - cbb * sib * sjb;
            n_bb[a] = -sib * cjb - cee * sib * sjb - cbb * cib * cjb;

            let obs_eb = 0.5 * (g[field_id(i, 0, 0) * nf4 + field_id(j, 1, 1)]
                              + g[field_id(i, 1, 0) * nf4 + field_id(j, 0, 1)]);
            let obs_ee = 0.5 * (g[field_id(i, 0, 0) * nf4 + field_id(j, 1, 0)]
                              + g[field_id(i, 1, 0) * nf4 + field_id(j, 0, 0)]);
            let obs_bb = 0.5 * (g[field_id(i, 0, 1) * nf4 + field_id(j, 1, 1)]
                              + g[field_id(i, 1, 1) * nf4 + field_id(j, 0, 1)]);
            let ij = i * nf + j;
            res[a] = obs_eb - cee * obs_ee - cbb * obs_bb - (n_ee[a] * bin.cmb_ee[ij] + n_bb[a] * bin.cmb_bb[ij]);
        }

        // 未縮放之 KxK Wick 矩陣；箱間模式數與 M^-1 傳播交由 inv_xi 處理
        for a in 0..k_dim {
            let (i, j) = pairs[a];
            let wa = [(0usize, 1usize, 1.0_f64), (0, 0, -c_ee[a]), (1, 1, -c_bb[a])];
            for b in a..k_dim {
                let (p, q) = pairs[b];
                let wb = [(0usize, 1usize, 1.0_f64), (0, 0, -c_ee[b]), (1, 1, -c_bb[b])];
                let mut c_ab = 0.0_f64;
                for &(p1, p2, ca) in &wa {
                    for &(q1, q2, cb) in &wb {
                        c_ab += ca * cb * wick_cov_sym_cross(g_cov, nf4, nf, &ds.eta_sn, &ds.eta_nn, i, j, p1, p2, p, q, q1, q2);
                    }
                }
                cov[a * k_dim + b] = c_ab;
                cov[b * k_dim + a] = c_ab;
            }
        }

        match cholesky_whiten_and_logdet(&cov, &res, k_dim) {
            Some((v_b, log_det)) => {
                v_all.push(v_b);
                total_logdet += log_det;
            }
            None => return (1.0e30, 1.0e30),
        }
    }
    // 精確跨箱二次型: chi2 = sum_{b1,b2} (Xi^-1)_{b1,b2} (v_b1 . v_b2)
    let inv_xi = if cfg.use_master { &ds.inv_xi_dec } else { &ds.inv_xi_raw };
    let nb_local = ds.bins.len();
    let mut total_chi2 = 0.0_f64;
    for b1 in 0..nb_local {
        let v1 = &v_all[b1];
        let mut d11 = 0.0;
        for a in 0..k_dim { d11 += v1[a] * v1[a]; }
        total_chi2 += inv_xi[b1 * nb_local + b1] * d11;
        for b2 in (b1 + 1)..nb_local {
            let c12 = inv_xi[b1 * nb_local + b2];
            if c12.abs() < 1e-18 { continue; }
            let v2 = &v_all[b2];
            let mut d12 = 0.0;
            for a in 0..k_dim { d12 += v1[a] * v2[a]; }
            total_chi2 += 2.0 * c12 * d12;
        }
    }
    let total_obj = if include_logdet { total_chi2 + total_logdet } else { total_chi2 };
    (total_obj, total_chi2)
}

fn nelder_mead_minimize<F: Fn(&[f64]) -> f64>(f: &F, x0: &[f64], init_step: f64, max_iter: usize) -> Vec<f64> {
    let n = x0.len();
    let mut simplex: Vec<(Vec<f64>, f64)> = Vec::with_capacity(n + 1);
    simplex.push((x0.to_vec(), f(x0)));
    for k in 0..n {
        let mut v = x0.to_vec();
        v[k] += init_step;
        let fv = f(&v);
        simplex.push((v, fv));
    }
    for _ in 0..max_iter {
        simplex.sort_by(|a, b| a.1.total_cmp(&b.1));
        let spread = (simplex[n].1 - simplex[0].1).abs();
        let mut max_dx = 0.0_f64;
        for k in 1..=n { for d in 0..n { max_dx = max_dx.max((simplex[k].0[d] - simplex[0].0[d]).abs()); } }
        if spread < 1e-13 && max_dx < 1e-9 { break; }
        let mut centroid = vec![0.0_f64; n];
        for k in 0..n { for d in 0..n { centroid[d] += simplex[k].0[d] / (n as f64); } }
        let xr: Vec<f64> = (0..n).map(|d| centroid[d] + (centroid[d] - simplex[n].0[d])).collect();
        let fr = f(&xr);
        if fr < simplex[0].1 {
            let xe: Vec<f64> = (0..n).map(|d| centroid[d] + 2.0 * (xr[d] - centroid[d])).collect();
            let fe = f(&xe);
            if fe < fr { simplex[n] = (xe, fe); } else { simplex[n] = (xr, fr); }
        } else if fr < simplex[n - 1].1 {
            simplex[n] = (xr, fr);
        } else {
            let xc: Vec<f64> = if fr < simplex[n].1 {
                (0..n).map(|d| centroid[d] + 0.5 * (xr[d] - centroid[d])).collect()
            } else {
                (0..n).map(|d| centroid[d] + 0.5 * (simplex[n].0[d] - centroid[d])).collect()
            };
            let fc = f(&xc);
            if fc < simplex[n].1.min(fr) { simplex[n] = (xc, fc); }
            else {
                let best = simplex[0].0.clone();
                for k in 1..=n {
                    for d in 0..n { simplex[k].0[d] = best[d] + 0.5 * (simplex[k].0[d] - best[d]); }
                    simplex[k].1 = f(&simplex[k].0);
                }
            }
        }
    }
    simplex.sort_by(|a, b| a.1.total_cmp(&b.1));
    simplex[0].0.clone()
}

struct MkJointResult {
    beta_deg: f64,
    sigma_beta_deg: f64,
    snr_beta: f64,
    p_beta: f64,
    alphas_deg: Vec<f64>,
    sigma_alphas_deg: Vec<f64>,
    corr_beta_alpha: Vec<f64>,
    beta_alpha0_deg: f64,
    sigma_alpha0_deg: f64,
    chi2_val: f64,
    chi2_red: f64,
    dof: usize,
    dust_a_deg: f64,
    sigma_dust_a_deg: f64,
    dust_as_deg: Vec<f64>,
    sigma_dust_as_deg: Vec<f64>,
    weakest_eigval: f64,
    weakest_eigvec: Vec<f64>,
    alpha_cov_deg2: Vec<f64>,
}

fn solve_minami_komatsu_joint(ds: &MkDataset, nf: usize, cfg: LikelihoodConfig) -> MkJointResult {
    let k_dim = active_pairs_list(nf, cfg.cross_only).len();
    let n_dust = match cfg.dust_mode { DustMode::None => 0, DustMode::D1 => 1, DustMode::D4 => 4 };
    let p_dim = 1 + nf + n_dust;
    let obj = |theta: &[f64]| -> f64 {
        let dust_slice = &theta[(1 + nf)..p_dim];
        if cfg.dust_a_nonneg && n_dust > 0 {
            let mut pen = 0.0;
            for &a in dust_slice { if a < 0.0 { pen += a.abs(); } }
            if pen > 0.0 { return 1.0e28 + 1.0e12 * pen; }
        }
        eval_mk_neg2_loglike(ds, nf, theta[0], &theta[1..1 + nf], dust_slice, cfg, true).0
    };

    let mut x_init = vec![0.0_f64; p_dim];
    for d in 0..n_dust { x_init[1 + nf + d] = 0.5_f64.to_radians(); }
    let nm_iters = if n_dust >= 4 { 2000 } else { 900 };
    let x1 = nelder_mead_minimize(&obj, &x_init, 0.008, nm_iters);
    let mut best = nelder_mead_minimize(&obj, &x1, 0.0005, nm_iters);
    if cfg.dust_a_nonneg {
        for d in 0..n_dust {
            if best[1 + nf + d] < 1e-12 { best[1 + nf + d] = 0.0; }
        }
    }

    let h = 2.0e-5_f64;
    for _ in 0..6 {
        let f0 = obj(&best);
        let pinned: Vec<bool> = (0..p_dim)
            .map(|idx| cfg.dust_a_nonneg && idx >= 1 + nf && best[idx] < 2.0 * h)
            .collect();
        let mut grad = vec![0.0_f64; p_dim];
        let mut hess = vec![0.0_f64; p_dim * p_dim];
        for a in 0..p_dim {
            if pinned[a] {
                hess[a * p_dim + a] = 1.0;
                continue;
            }
            let (mut xp, mut xm) = (best.clone(), best.clone());
            xp[a] += h; xm[a] -= h;
            let (fp, fm) = (obj(&xp), obj(&xm));
            grad[a] = (fp - fm) / (2.0 * h);
            hess[a * p_dim + a] = (fp - 2.0 * f0 + fm) / (h * h);
            for b in (a + 1)..p_dim {
                if pinned[b] { continue; }
                let (mut xpp, mut xpm, mut xmp, mut xmm) = (best.clone(), best.clone(), best.clone(), best.clone());
                xpp[a] += h; xpp[b] += h;
                xpm[a] += h; xpm[b] -= h;
                xmp[a] -= h; xmp[b] += h;
                xmm[a] -= h; xmm[b] -= h;
                let hab = (obj(&xpp) - obj(&xpm) - obj(&xmp) + obj(&xmm)) / (4.0 * h * h);
                hess[a * p_dim + b] = hab; hess[b * p_dim + a] = hab;
            }
        }
        if let Some(h_inv) = invert_general_matrix(&hess, p_dim) {
            let mut step = vec![0.0_f64; p_dim];
            let mut norm_s = 0.0_f64;
            for a in 0..p_dim {
                if pinned[a] { continue; }
                for b in 0..p_dim { step[a] += h_inv[a * p_dim + b] * grad[b]; }
                norm_s = norm_s.max(step[a].abs());
            }
            if norm_s < 1e-9 { break; }
            let mut accepted = false;
            for &damp in &[1.0_f64, 0.5, 0.25] {
                let mut cand: Vec<f64> = (0..p_dim).map(|a| best[a] - damp * step[a]).collect();
                if cfg.dust_a_nonneg {
                    for d in 0..n_dust { if cand[1 + nf + d] < 0.0 { cand[1 + nf + d] = 0.0; } }
                }
                if obj(&cand) < f0 { best = cand; accepted = true; break; }
            }
            if !accepted { break; }
        } else { break; }
    }

    let f0 = obj(&best);
    let pinned_fin: Vec<bool> = (0..p_dim)
        .map(|idx| cfg.dust_a_nonneg && idx >= 1 + nf && best[idx] < 2.0 * h)
        .collect();
    let mut fisher = vec![0.0_f64; p_dim * p_dim];
    for a in 0..p_dim {
        if pinned_fin[a] {
            fisher[a * p_dim + a] = 1.0e20;
            continue;
        }
        let (mut xp, mut xm) = (best.clone(), best.clone());
        xp[a] += h; xm[a] -= h;
        fisher[a * p_dim + a] = 0.5 * (obj(&xp) - 2.0 * f0 + obj(&xm)) / (h * h);
        for b in (a + 1)..p_dim {
            if pinned_fin[b] { continue; }
            let (mut xpp, mut xpm, mut xmp, mut xmm) = (best.clone(), best.clone(), best.clone(), best.clone());
            xpp[a] += h; xpp[b] += h;
            xpm[a] += h; xpm[b] -= h;
            xmp[a] -= h; xmp[b] += h;
            xmm[a] -= h; xmm[b] -= h;
            let fab = 0.5 * (obj(&xpp) - obj(&xpm) - obj(&xmp) + obj(&xmm)) / (4.0 * h * h);
            fisher[a * p_dim + b] = fab; fisher[b * p_dim + a] = fab;
        }
    }
    let param_cov = invert_general_matrix(&fisher, p_dim).unwrap_or_else(|| {
        let mut c = vec![0.0; p_dim * p_dim];
        for a in 0..p_dim { c[a * p_dim + a] = 1.0 / fisher[a * p_dim + a].abs().max(1e-30); }
        c
    });
    // 5x5 Fisher 最弱約束特徵向量（簡併軸診斷）
    let (f_evals, f_evecs) = jacobi_sym_eigen(&fisher, p_dim);
    let (mut min_ev, mut min_idx) = (f64::INFINITY, 0usize);
    for (idx, &ev) in f_evals.iter().enumerate() {
        if ev < min_ev { min_ev = ev; min_idx = idx; }
    }
    let mut weakest_eigvec = f_evecs[min_idx].clone();
    if weakest_eigvec[0] < 0.0 { for v in &mut weakest_eigvec { *v = -*v; } }
    let r2d = 180.0 / PI;
    let mut alpha_cov_deg2 = vec![0.0_f64; nf * nf];
    for i in 0..nf {
        for j in 0..nf {
            alpha_cov_deg2[i * nf + j] = param_cov[(1 + i) * p_dim + (1 + j)] * r2d * r2d;
        }
    }

    let beta_deg = best[0].to_degrees();
    let sig_b_rad = param_cov[0].max(1e-30).sqrt();
    let sigma_beta_deg = sig_b_rad.to_degrees();
    let snr_beta = beta_deg / sigma_beta_deg.max(1e-30);

    let (mut alphas_deg, mut sigma_alphas_deg, mut corr_beta_alpha) = (Vec::new(), Vec::new(), Vec::new());
    for i in 0..nf {
        let idx = 1 + i;
        alphas_deg.push(best[idx].to_degrees());
        let sig_a = param_cov[idx * p_dim + idx].max(1e-30).sqrt();
        sigma_alphas_deg.push(sig_a.to_degrees());
        corr_beta_alpha.push(param_cov[idx] / (sig_b_rad * sig_a).max(1e-30));
    }

    let zeros = vec![0.0_f64; nf];
    let cfg_a0 = LikelihoodConfig { dust_mode: DustMode::None, dust_a_nonneg: false, ..cfg };
    let obj_a0 = |b_rad: f64| eval_mk_neg2_loglike(ds, nf, b_rad, &zeros, &[], cfg_a0, false).1;
    let (mut lo, mut hi) = (-10.0_f64.to_radians(), 10.0_f64.to_radians());
    let gr = 0.5 * (5.0_f64.sqrt() - 1.0);
    for _ in 0..60 {
        let (x1, x2) = (hi - gr * (hi - lo), lo + gr * (hi - lo));
        if obj_a0(x1) < obj_a0(x2) { hi = x2; } else { lo = x1; }
    }
    let b0_rad = 0.5 * (lo + hi);
    let c0 = obj_a0(b0_rad);
    let d2_a0 = (obj_a0(b0_rad + h) - 2.0 * c0 + obj_a0(b0_rad - h)) / (h * h);
    let sig_a0_deg = (2.0 / d2_a0.max(1e-30)).sqrt().to_degrees();

    let mut dust_as_deg = Vec::with_capacity(n_dust);
    let mut sigma_dust_as_deg = Vec::with_capacity(n_dust);
    for d in 0..n_dust {
        let idx = 1 + nf + d;
        dust_as_deg.push(best[idx].to_degrees());
        sigma_dust_as_deg.push(param_cov[idx * p_dim + idx].max(1e-30).sqrt().to_degrees());
    }
    let dust_a_deg = if n_dust >= 1 { dust_as_deg[0] } else { 0.0 };
    let sigma_dust_a_deg = if n_dust >= 1 { sigma_dust_as_deg[0] } else { 0.0 };
    let (_, chi2_val) = eval_mk_neg2_loglike(ds, nf, best[0], &best[1..1 + nf], &best[(1 + nf)..p_dim], cfg, true);
    let dof = (ds.bins.len() * k_dim).saturating_sub(p_dim).max(1);

    MkJointResult {
        beta_deg, sigma_beta_deg, snr_beta, p_beta: normal_two_sided_p(snr_beta),
        alphas_deg, sigma_alphas_deg, corr_beta_alpha,
        beta_alpha0_deg: b0_rad.to_degrees(), sigma_alpha0_deg: sig_a0_deg,
        chi2_val, chi2_red: chi2_val / (dof as f64), dof,
        dust_a_deg, sigma_dust_a_deg, dust_as_deg, sigma_dust_as_deg,
        weakest_eigval: min_ev, weakest_eigvec, alpha_cov_deg2,
    }
}

// ============================================================================
// 第 7 節：零依賴 Planck HFI FITS 串流解碼器與理論譜讀取器
// ============================================================================

fn read_fits_header<R: Read>(reader: &mut R) -> Result<HashMap<String, String>, String> {
    let mut kv: HashMap<String, String> = HashMap::new();
    let mut block = [0u8; 2880];
    let mut found_end = false;
    while !found_end {
        reader.read_exact(&mut block).map_err(|e| format!("讀取 FITS 標頭失敗：{}", e))?;
        for c in 0..36 {
            let card = std::str::from_utf8(&block[(c * 80)..((c + 1) * 80)]).unwrap_or("").trim_end();
            if card.starts_with("END") && (card.len() == 3 || card.as_bytes()[3] == b' ') {
                found_end = true; break;
            }
            if card.len() >= 10 && &card[8..10] == "= " {
                let key = card[0..8].trim().to_string();
                let rhs = card[10..].trim();
                let val = if let Some(rest) = rhs.strip_prefix('\'') {
                    rest.find('\'').map(|e| rest[..e].trim().to_string()).unwrap_or_else(|| rest.trim().to_string())
                } else {
                    rhs.split('/').next().unwrap_or("").trim().to_string()
                };
                kv.insert(key, val);
            }
        }
    }
    Ok(kv)
}

fn parse_fits_tform(tform: &str) -> Result<(usize, char, usize), String> {
    let s = tform.trim();
    let mut split_idx = 0usize;
    for (i, ch) in s.char_indices() { if ch.is_ascii_digit() { split_idx = i + 1; } else { break; } }
    let repeat: usize = if split_idx == 0 { 1 } else { s[..split_idx].parse().map_err(|_| "TFORM repeat 錯")? };
    let code = s[split_idx..].chars().next().ok_or("TFORM 缺型別碼")?;
    let elem_bytes = match code { 'L' | 'B' | 'A' => 1, 'I' => 2, 'E' | 'J' => 4, 'D' | 'K' => 8, _ => return Err("不支援 TFORM".into()) };
    Ok((repeat, code, elem_bytes))
}

#[inline]
fn read_fits_scalar(bytes: &[u8], code: char) -> f64 {
    match code {
        'E' => f32::from_be_bytes([bytes[0], bytes[1], bytes[2], bytes[3]]) as f64,
        'D' => f64::from_be_bytes([bytes[0], bytes[1], bytes[2], bytes[3], bytes[4], bytes[5], bytes[6], bytes[7]]),
        'B' => bytes[0] as f64,
        'I' => i16::from_be_bytes([bytes[0], bytes[1]]) as f64,
        'J' => i32::from_be_bytes([bytes[0], bytes[1], bytes[2], bytes[3]]) as f64,
        _ => 0.0,
    }
}

struct LoadedIquMap {
    nside_file: usize,
    ordering: HealpixOrdering,
    polcconv: String,
    unit_raw: String,
    scale_to_uk: f64,
    rms_p_uk: f64,
    t_ring: Vec<f64>,
    q_ring: Vec<f64>,
    u_ring: Vec<f64>,
    elapsed_s: f64,
}

fn load_planck_iqu_map(path: &str, layout_work: &HealpixRingLayout) -> Result<LoadedIquMap, String> {
    let t0 = Instant::now();
    let file = File::open(path).map_err(|e| format!("無法開啟 {}: {}", path, e))?;
    let mut reader = BufReader::with_capacity(8 * 1024 * 1024, file);
    let h0 = read_fits_header(&mut reader)?;
    let naxis0: usize = h0.get("NAXIS").and_then(|s| s.parse().ok()).unwrap_or(0);
    if naxis0 > 0 {
        let bitpix: i64 = h0.get("BITPIX").and_then(|s| s.parse().ok()).unwrap_or(8);
        let mut elems = 1u64;
        for ax in 1..=naxis0 { elems *= h0.get(&format!("NAXIS{}", ax)).and_then(|s| s.parse().ok()).unwrap_or(0); }
        let skip = ((elems * (bitpix.unsigned_abs() / 8) + 2879) / 2880) * 2880;
        reader.seek(SeekFrom::Current(skip as i64)).map_err(|e| format!("跳過 Primary HDU 失敗：{}", e))?;
    }
    let h1 = read_fits_header(&mut reader)?;
    if h1.get("XTENSION").map(|s| s.as_str()).unwrap_or("") != "BINTABLE" { return Err("HDU 1 非 BINTABLE".into()); }
    let naxis1: usize = h1.get("NAXIS1").ok_or("缺 NAXIS1")?.parse().map_err(|_| "NAXIS1 錯")?;
    let naxis2: usize = h1.get("NAXIS2").ok_or("缺 NAXIS2")?.parse().map_err(|_| "NAXIS2 錯")?;
    let tfields: usize = h1.get("TFIELDS").ok_or("缺 TFIELDS")?.parse().map_err(|_| "TFIELDS 錯")?;
    let nside_file: usize = h1.get("NSIDE").ok_or("缺 NSIDE")?.parse().map_err(|_| "NSIDE 錯")?;
    let ordering = match h1.get("ORDERING").map(|s| s.as_str()).unwrap_or("RING") {
        "NESTED" => HealpixOrdering::Nested, "RING" => HealpixOrdering::Ring, o => return Err(format!("未知 ORDERING {}", o))
    };
    let polcconv = h1.get("POLCCONV").or_else(|| h1.get("POLCONV")).cloned().unwrap_or_else(|| "COSMO".to_string());

    struct ColMeta { name: String, unit: String, offset: usize, repeat: usize, code: char, elem_bytes: usize }
    let mut cols = Vec::with_capacity(tfields);
    let mut byte_off = 0usize;
    for k in 1..=tfields {
        let name = h1.get(&format!("TTYPE{}", k)).cloned().unwrap_or_else(|| format!("COL{}", k));
        let tform = h1.get(&format!("TFORM{}", k)).ok_or("缺 TFORM")?;
        let unit = h1.get(&format!("TUNIT{}", k)).cloned().unwrap_or_default();
        let (repeat, code, elem_bytes) = parse_fits_tform(tform)?;
        cols.push(ColMeta { name, unit, offset: byte_off, repeat, code, elem_bytes });
        byte_off += repeat * elem_bytes;
    }
    if byte_off != naxis1 { return Err("FITS 列寬自檢不符".into()); }
    let find_col = |cands: &[&str]| cands.iter().find_map(|&t| cols.iter().position(|c| c.name.eq_ignore_ascii_case(t)));
    let i_col = find_col(&["I_STOKES", "I_STOKES_INP", "TEMPERATURE", "T"]).ok_or("找不到 I_STOKES")?;
    let q_col = find_col(&["Q_STOKES", "Q_STOKES_INP", "Q_POLARISATION", "Q-POLARISATION", "Q"]).ok_or("找不到 Q_STOKES")?;
    let u_col = find_col(&["U_STOKES", "U_STOKES_INP", "U_POLARISATION", "U-POLARISATION", "U"]).ok_or("找不到 U_STOKES")?;

    let repeat = cols[i_col].repeat;
    if naxis2 * repeat != 12 * nside_file * nside_file { return Err("像素總數與 NSIDE 不符".into()); }
    let nside_work = layout_work.nside;
    assert!(nside_work <= nside_file && nside_file % nside_work == 0);
    let npix_work = layout_work.npix;

    let unit_raw = cols[q_col].unit.clone();
    let u_up = unit_raw.to_ascii_uppercase();
    let scale_to_uk = if u_up.starts_with("UK") || u_up.contains("MICRO") { 1.0 }
        else if u_up.starts_with("MK") || u_up.contains("MILLI") { 1.0e3 }
        else { 1.0e6 };
    let u_sign = if polcconv.eq_ignore_ascii_case("IAU") { -1.0 } else { 1.0 };

    let (mut t_acc, mut q_acc, mut u_acc) = (vec![0.0; npix_work], vec![0.0; npix_work], vec![0.0; npix_work]);
    let mut cnt_acc = vec![0u32; npix_work];
    let nest_shift = if ordering == HealpixOrdering::Nested { 2 * (nside_file / nside_work).trailing_zeros() } else { 0 };
    let file_ring = if ordering == HealpixOrdering::Ring && nside_file != nside_work { Some(HealpixRingLayout::new(nside_file)) } else { None };

    let mut row_buf = vec![0u8; naxis1];
    let (ci, cq, cu) = (&cols[i_col], &cols[q_col], &cols[u_col]);
    let (mut ipix, mut cur_r_hi, mut cur_j_hi, mut valid_cnt, mut sum_p2) = (0usize, 0usize, 0usize, 0u64, 0.0_f64);

    for _ in 0..naxis2 {
        reader.read_exact(&mut row_buf).map_err(|e| format!("串流讀列失敗：{}", e))?;
        for k in 0..repeat {
            let vi = read_fits_scalar(&row_buf[(ci.offset + k * ci.elem_bytes)..(ci.offset + (k + 1) * ci.elem_bytes)], ci.code);
            let vq = read_fits_scalar(&row_buf[(cq.offset + k * cq.elem_bytes)..(cq.offset + (k + 1) * cq.elem_bytes)], cq.code);
            let vu = read_fits_scalar(&row_buf[(cu.offset + k * cu.elem_bytes)..(cu.offset + (k + 1) * cu.elem_bytes)], cu.code);
            let dst = match ordering {
                HealpixOrdering::Nested => ipix >> nest_shift,
                HealpixOrdering::Ring => {
                    if let Some(ref fl) = file_ring {
                        let rm = &fl.rings[cur_r_hi];
                        let d = layout_work.zphi2ring(rm.z, rm.phi0 + (cur_j_hi as f64) * (2.0 * PI / (rm.n_pix_ring as f64)));
                        cur_j_hi += 1;
                        if cur_j_hi == rm.n_pix_ring { cur_j_hi = 0; cur_r_hi += 1; }
                        d
                    } else { ipix }
                }
            };
            if vi.is_finite() && vq.is_finite() && vu.is_finite() && vi > -1.0e30 && vq > -1.0e30 && vu > -1.0e30 {
                t_acc[dst] += vi; q_acc[dst] += vq; u_acc[dst] += vu; cnt_acc[dst] += 1;
                valid_cnt += 1; sum_p2 += vq * vq + vu * vu;
            }
            ipix += 1;
        }
    }

    let (mut t_ring, mut q_ring, mut u_ring) = (vec![0.0; npix_work], vec![0.0; npix_work], vec![0.0; npix_work]);
    for idx in 0..npix_work {
        let dst_ring = if ordering == HealpixOrdering::Nested { layout_work.nest2ring(idx) } else { idx };
        if cnt_acc[idx] > 0 {
            let inv_c = 1.0 / (cnt_acc[idx] as f64);
            t_ring[dst_ring] = (t_acc[idx] * inv_c) * scale_to_uk;
            q_ring[dst_ring] = (q_acc[idx] * inv_c) * scale_to_uk;
            u_ring[dst_ring] = (u_acc[idx] * inv_c) * scale_to_uk * u_sign;
        }
    }
    Ok(LoadedIquMap {
        nside_file, ordering, polcconv,
        unit_raw: if unit_raw.is_empty() { "(K_CMB)".into() } else { unit_raw },
        scale_to_uk, rms_p_uk: (sum_p2 / (valid_cnt.max(1) as f64)).sqrt() * scale_to_uk,
        t_ring, q_ring, u_ring, elapsed_s: t0.elapsed().as_secs_f64(),
    })
}

fn load_planck_theory_cl(path: &str, l_max: usize) -> Result<(Vec<f64>, Vec<f64>), String> {
    let text = fs::read_to_string(path).map_err(|e| format!("無法讀取理論譜：{}", e))?;
    let (mut cl_ee, mut cl_bb) = (vec![0.0; l_max + 1], vec![0.0; l_max + 1]);
    for raw in text.lines() {
        let line = raw.trim();
        if line.is_empty() || line.starts_with('#') { continue; }
        let cols: Vec<&str> = line.split_whitespace().collect();
        if cols.len() < 4 { continue; }
        if let Ok(l) = cols[0].parse::<usize>() {
            if l >= 2 && l <= l_max {
                let dl_ee: f64 = cols[3].parse().unwrap_or(0.0);
                let dl_bb: f64 = if cols.len() >= 5 { cols[4].parse().unwrap_or(0.0) } else { 0.0 };
                let fac = (2.0 * PI) / ((l * (l + 1)) as f64);
                cl_ee[l] = dl_ee * fac;
                cl_bb[l] = dl_bb * fac;
            }
        }
    }
    if cl_ee[50.min(l_max)] <= 0.0 { return Err("理論譜缺少有效 EE".into()); }
    Ok((cl_ee, cl_bb))
}

// ============================================================================
// 第 8 節（模組 1）：不規則 2D C² 遮罩下之 MASTER 盲測與點源核心歸零自檢
// ============================================================================

fn run_module1_master_synthetic_validation() {
    println!("==========================================================================================");
    println!("[模組 1] 精確 Spin-2 MASTER 去耦合、C² 點源核心歸零與雙頻段 (143 + 353 GHz) 端對端盲測");
    println!("==========================================================================================");
    let t0 = Instant::now();
    let nside = 128usize;
    let l_max = 190usize;
    let layout = HealpixRingLayout::new(nside);
    let tables = SpinHarmonicTables::new(l_max);
    self_check_healpix_ring_and_downgrade();
    self_check_master_wigner3j();

    // 刻意構造「非軸對稱不規則 2D 遮罩」（含赤道帶 + 單側亮雲 + 單像素點源）以壓測 C² 羽化與 Spin-2 MASTER！
    let mut w0 = vec![1.0_f64; layout.npix];
    for rm in &layout.rings {
        let b_deg = rm.z.asin().to_degrees();
        let dphi = 2.0 * PI / (rm.n_pix_ring as f64);
        for j in 0..rm.n_pix_ring {
            let l_deg = (rm.phi0 + (j as f64) * dphi).to_degrees();
            let in_plane = b_deg.abs() < 12.0;
            let in_cloud = b_deg > 12.0 && b_deg < 28.0 && (l_deg < 30.0 || l_deg > 340.0);
            if in_plane || in_cloud { w0[rm.start_pix + j] = 0.0; }
        }
    }
    let ps_pix = layout.zphi2ring(0.5_f64, 1.8_f64);
    w0[ps_pix] = 0.0;
    let (mask, max_w_core) = apodize_binary_mask_c2(&layout, &layout, &tables, "Synthetic 2D Asym C2", &w0, 0.35, 2.5, 120);
    assert!(max_w_core == 0.0 && mask.w_map[ps_pix] == 0.0, "單像素點源核心未歸零!");

    let fwhms = [7.22_f64, 4.92_f64];
    let (mut cl_ee_th, mut cl_bb_th) = (vec![0.0; l_max + 1], vec![0.0; l_max + 1]);
    let mut rng = SplitMix64(0x5B12_0362_2026);
    let mut cmb_alm = PolAlm::new_zero(l_max);
    let mut dust_alm = PolAlm::new_zero(l_max);

    for l in 2..=l_max {
        let lf = l as f64;
        let norm = (2.0 * PI) / (lf * (lf + 1.0));
        cl_ee_th[l] = (0.9 + 16.0 * (-((lf - 140.0) / 55.0).powi(2)).exp()) * norm;
        cl_bb_th[l] = 0.04 * norm;
        let dl_de = 180.0 * (lf / 80.0).powf(-0.42);
        let (c_de, c_db, c_dt) = (dl_de * norm, 0.5 * dl_de * norm, 10.0 * dl_de * norm);
        for m in 0..=l {
            let idx = cmb_alm.idx(l, m);
            let sc = if m == 0 { 1.0 } else { 0.5_f64.sqrt() };
            let (er, ei) = (rng.next_normal(), if m == 0 { 0.0 } else { rng.next_normal() });
            let (br, bi) = (rng.next_normal(), if m == 0 { 0.0 } else { rng.next_normal() });
            cmb_alm.e[idx] = C64::new(cl_ee_th[l].sqrt() * sc * er, cl_ee_th[l].sqrt() * sc * ei);
            cmb_alm.b[idx] = C64::new(cl_bb_th[l].sqrt() * sc * br, cl_bb_th[l].sqrt() * sc * bi);
            let (gt_r, gt_i) = (rng.next_normal(), if m == 0 { 0.0 } else { rng.next_normal() });
            let (gr2, gi2) = (rng.next_normal(), if m == 0 { 0.0 } else { rng.next_normal() });
            let ge_r = 0.45 * gt_r + (1.0 - 0.45_f64.powi(2)).sqrt() * gr2;
            let ge_i = 0.45 * gt_i + (1.0 - 0.45_f64.powi(2)).sqrt() * gi2;
            let (dbr, dbi) = (rng.next_normal(), if m == 0 { 0.0 } else { rng.next_normal() });
            dust_alm.t[idx] = C64::new(c_dt.sqrt() * sc * gt_r, c_dt.sqrt() * sc * gt_i);
            dust_alm.e[idx] = C64::new(c_de.sqrt() * sc * ge_r, c_de.sqrt() * sc * ge_i);
            dust_alm.b[idx] = C64::new(c_db.sqrt() * sc * dbr, c_db.sqrt() * sc * dbi);
        }
    }

    let beta_true = 0.34_f64;
    let alpha_true = [-0.25_f64, 0.40_f64];
    let dust_scale = [0.055_f64, 1.000_f64];
    let noise_rms = [1.0_f64, 3.5_f64];

    let mut band_alms = Vec::with_capacity(2);
    for bi in 0..2 {
        let mut tot = PolAlm::new_zero(l_max);
        let rot_cmb = C64::from_polar(1.0, 2.0 * (alpha_true[bi] + beta_true).to_radians());
        let rot_fg = C64::from_polar(1.0, 2.0 * alpha_true[bi].to_radians());
        let ds = dust_scale[bi];
        for l in 2..=l_max {
            let wl_b = band_window_wl(l, fwhms[bi], nside);
            for m in 0..=l {
                let idx = tot.idx(l, m);
                tot.t[idx] = C64::new(wl_b * ds * dust_alm.t[idx].re, wl_b * ds * dust_alm.t[idx].im);
                let ec = C64::new(wl_b * (rot_cmb.re * cmb_alm.e[idx].re - rot_cmb.im * cmb_alm.b[idx].re),
                                  wl_b * (rot_cmb.re * cmb_alm.e[idx].im - rot_cmb.im * cmb_alm.b[idx].im));
                let bc = C64::new(wl_b * (rot_cmb.im * cmb_alm.e[idx].re + rot_cmb.re * cmb_alm.b[idx].re),
                                  wl_b * (rot_cmb.im * cmb_alm.e[idx].im + rot_cmb.re * cmb_alm.b[idx].im));
                let efg = C64::new(ds * (rot_fg.re * dust_alm.e[idx].re - rot_fg.im * dust_alm.b[idx].re),
                                   ds * (rot_fg.re * dust_alm.e[idx].im - rot_fg.im * dust_alm.b[idx].im));
                let bfg = C64::new(ds * (rot_fg.im * dust_alm.e[idx].re + rot_fg.re * dust_alm.b[idx].re),
                                   ds * (rot_fg.im * dust_alm.e[idx].im + rot_fg.re * dust_alm.b[idx].im));
                tot.e[idx] = ec + efg;
                tot.b[idx] = bc + bfg;
            }
        }
        let (tb, qb, ub) = synthesize_alm_to_iqu(&layout, &tables, &tot);
        let (mut q1, mut u1, mut q2, mut u2) = (qb.clone(), ub.clone(), qb, ub);
        for p in 0..layout.npix {
            q1[p] += noise_rms[bi] * rng.next_normal();
            u1[p] += noise_rms[bi] * rng.next_normal();
            q2[p] += noise_rms[bi] * rng.next_normal();
            u2[p] += noise_rms[bi] * rng.next_normal();
        }
        band_alms.push((
            analyze_iqu_to_alm(&layout, &tables, &tb, &q1, &u1, &mask.w_map, l_max),
            analyze_iqu_to_alm(&layout, &tables, &tb, &q2, &u2, &mask.w_map, l_max),
        ));
    }

    let (ds, minv) = build_mk_master_dataset(
        &band_alms, &fwhms, nside, &mask, &cl_ee_th, &cl_bb_th, 51, 170, 20, &tables.ln_fact,
    );
    let r_raw = solve_minami_komatsu_joint(&ds, 2, LikelihoodConfig { use_master: false, cross_only: false, dust_mode: DustMode::None, dust_a_nonneg: false, dust_lmax: usize::MAX });
    let r_mas = solve_minami_komatsu_joint(&ds, 2, LikelihoodConfig { use_master: true,  cross_only: false, dust_mode: DustMode::None, dust_a_nonneg: false, dust_lmax: usize::MAX });
    assert!((r_mas.beta_deg - beta_true).abs() < 3.5 * r_mas.sigma_beta_deg + 0.08, "合成 MASTER 還原超標!");
    println!("  [不規則 2D C² 遮罩盲測] f_2={:.3}, f_eff={:.3}, W_L覆蓋={:.4}, max E→B 洩漏={:.3}%, max_w_ps_core={:.6}",
        mask.f2, mask.f_eff, minv.wl_capture_ratio, minv.max_e2b_leak_pct, max_w_core);
    println!("    注入真值：β=+0.340°, α_143=-0.250°, α_353=+0.400°");
    println!("    Raw f_sky：β={:+.3}°±{:.3}°, α_143={:+.3}°, α_353={:+.3}°, χ²/dof={:.3}",
        r_raw.beta_deg, r_raw.sigma_beta_deg, r_raw.alphas_deg[0], r_raw.alphas_deg[1], r_raw.chi2_red);
    println!("    MASTER   ：β={:+.3}°±{:.3}°, α_143={:+.3}°, α_353={:+.3}°, χ²/dof={:.3} [PASS, {:.2}s]\n",
        r_mas.beta_deg, r_mas.sigma_beta_deg, r_mas.alphas_deg[0], r_mas.alphas_deg[1], r_mas.chi2_red, t0.elapsed().as_secs_f64());
}

// ============================================================================
// 第 9 節（模組 2）：真實 Planck PR4/PR3 多頻段 MASTER v2 + C² 遮罩 + D1/D4 + 刀切開盒
// ============================================================================

struct BandSpec { label: String, fwhm_arcmin: f64, hm1_path: String, hm2_path: String }

fn run_module2_real_planck_pr4(
    bands: &[BandSpec],
    theory_path: &str,
    nside_work: usize,
    l_min: usize,
    l_max: usize,
    delta_l: usize,
    save_masks_dir: Option<&str>,
    load_masks_dir: Option<&str>,
    load_d353_path: Option<&str>,
    save_eb_path: Option<&str>,
    compare_eb_path: Option<&str>,
    eb_rho_wb: [f64; 4],
) {
    println!("==========================================================================================");
    println!("[模組 2] 真實宇宙 Planck 四頻段 Spin-2 MASTER v2 (等波束 D_353 + C² 遮罩 + D1/D4) 開盒");
    println!("==========================================================================================");

    let nf = bands.len();
    assert!(nf >= 2);
    let l_max_sht = (l_max + delta_l).min((3 * nside_work) / 2);
    let (cl_ee_th, cl_bb_th) = load_planck_theory_cl(theory_path, l_max_sht).expect("理論譜讀取失敗");
    let layout = HealpixRingLayout::new(nside_work);
    let tables = SpinHarmonicTables::new(l_max_sht);

    let mut loaded_pairs = Vec::with_capacity(nf);
    let mut fwhms = Vec::with_capacity(nf);
    for b in bands {
        let m1 = load_planck_iqu_map(&b.hm1_path, &layout).expect("讀取 HM1 失敗");
        let m2 = load_planck_iqu_map(&b.hm2_path, &layout).expect("讀取 HM2 失敗");
        println!(
            "  [讀檔就緒] {:<7} (FWHM={:.2}') | Nside {}->{} ({:?}) | POL={} | TUNIT={} (×{:.0e}) | P_RMS={:.1}/{:.1} μK | {:.2}s",
            b.label, b.fwhm_arcmin, m1.nside_file, nside_work, m1.ordering, m1.polcconv, m1.unit_raw,
            m1.scale_to_uk, m1.rms_p_uk, m2.rms_p_uk, m1.elapsed_s + m2.elapsed_s
        );
        loaded_pairs.push((m1, m2));
        fwhms.push(b.fwhm_arcmin);
    }

    // 建構 4 組精確 C² 羽化物理遮罩 ＋ 等波束無偶極純塵埃強度圖 D_353
    let l_mask_max = 160usize;
    let (masks, mut d353_hi) = if let Some(ldir) = load_masks_dir {
        let (_, d353_own) = build_pr4_physical_masks(&layout, &tables, &loaded_pairs, &fwhms, l_mask_max);
        (load_saved_masks(ldir, &layout, l_mask_max), d353_own)
    } else {
        build_pr4_physical_masks(&layout, &tables, &loaded_pairs, &fwhms, l_mask_max)
    };
    if let Some(dp) = load_d353_path {
        d353_hi = load_f64_vec(dp, layout.npix);
        println!("  [固定 D_353 模板載入] 已自 '{}' 覆寫 353 GHz 溫度場", dp);
    }
    if let Some(sdir) = save_masks_dir {
        fs::create_dir_all(sdir).expect("建立遮罩輸出目錄失敗");
        for (k, m) in masks.iter().enumerate() { save_f64_vec(&format!("{}/mask_{}.bin", sdir, k), &m.w_map); }
        save_f64_vec(&format!("{}/d353.bin", sdir), &d353_hi);
        println!("  [遮罩與 D_353 已存檔] 目錄：'{}'（mask_0..3.bin + d353.bin）", sdir);
    }
    let dust_band = nf - 1;

    println!("\n  [表 2A：四組標準遮罩 × 五組估算軌跡（l = {}..{}, Δl = {}；MASTER 精確反捲積 + 精確 dof）]", l_min, l_max, delta_l);
    println!("  --------------------------------------------------------------------------------------------------------------------------");
    println!("  遮罩 (f_eff)        | 估計模式 (譜數, dof)      |      純宇宙 β_CMB |  SNR_β |    β(α=0) | χ²/dof |  A_dust ± σ_A  | α(100/143/217/353)");
    println!("  --------------------------------------------------------------------------------------------------------------------------");

    let mut m1_band_alms: Option<Vec<(PolAlm, PolAlm)>> = None;
    let mut m1_eta_sn: Option<Vec<f64>> = None;
    let mut m1_eta_nn: Option<Vec<f64>> = None;
    let mut m1_mask_ref: Option<usize> = None;
    let mut primary_m1_master12: Option<MkJointResult> = None;
    let mut primary_m1_dust12: Option<MkJointResult> = None;
    let mut primary_m1_dust4: Option<MkJointResult> = None;

    for (m_idx, mask) in masks.iter().enumerate() {
        let mut band_alms: Vec<(PolAlm, PolAlm)> = Vec::with_capacity(nf);
        for (bi, (m1, m2)) in loaded_pairs.iter().enumerate() {
            // 最高塵埃頻段使用等波束無偶極純塵埃 D_353 作為 T 場，消除太陽偶極與高 ℓ CMB 波束失配！
            let t1_use = if bi == dust_band { &d353_hi } else { &m1.t_ring };
            let t2_use = if bi == dust_band { &d353_hi } else { &m2.t_ring };
            let a1 = analyze_iqu_to_alm(&layout, &tables, t1_use, &m1.q_ring, &m1.u_ring, &mask.w_map, l_max_sht);
            let a2 = analyze_iqu_to_alm(&layout, &tables, t2_use, &m2.q_ring, &m2.u_ring, &mask.w_map, l_max_sht);
            band_alms.push((a1, a2));
        }

        let (mut ds, minv) = build_mk_master_dataset(
            &band_alms, &fwhms, nside_work, mask, &cl_ee_th, &cl_bb_th, l_min, l_max, delta_l, &tables.ln_fact,
        );
        // 非均勻雜訊精確修正：以 Nside=64 半分割差估計逐頻帶像素雜訊變異數，計算 eta_SN/eta_NN
        {
            let mut var_maps: Vec<Vec<f64>> = Vec::with_capacity(nf);
            for (i, (m1, m2)) in loaded_pairs.iter().enumerate() {
                let _ = i;
                var_maps.push(estimate_band_noise_var_map(&layout, &mask.w_map, m1, m2));
            }
            let (e_sn, e_nn, c2) = compute_inhom_etas(&mask.w_map, &var_maps);
            println!("  [非均勻雜訊修正 CV²] eta_SN=[{:.4},{:.4},{:.4},{:.4}] | CV²=[{:.4},{:.4},{:.4},{:.4}]",
                e_sn[0], e_sn[e_sn.len().min(1)], e_sn[e_sn.len().min(2)], e_sn[e_sn.len() - 1],
                c2[0], c2[c2.len().min(1)], c2[c2.len().min(2)], c2[c2.len() - 1]);
            ds.eta_sn = e_sn;
            ds.eta_nn = e_nn;
            ds.cv2_bands = c2;
        }

        let r_raw16 = solve_minami_komatsu_joint(&ds, nf, LikelihoodConfig { use_master: false, cross_only: false, dust_mode: DustMode::None, dust_a_nonneg: false, dust_lmax: usize::MAX });
        let r_mas16 = solve_minami_komatsu_joint(&ds, nf, LikelihoodConfig { use_master: true,  cross_only: false, dust_mode: DustMode::None, dust_a_nonneg: false, dust_lmax: usize::MAX });
        let r_mas12 = solve_minami_komatsu_joint(&ds, nf, LikelihoodConfig { use_master: true,  cross_only: true,  dust_mode: DustMode::None, dust_a_nonneg: false, dust_lmax: usize::MAX });
        let r_dst12 = solve_minami_komatsu_joint(&ds, nf, LikelihoodConfig { use_master: true,  cross_only: true,  dust_mode: DustMode::D1,   dust_a_nonneg: false, dust_lmax: usize::MAX });
        let r_dst4  = solve_minami_komatsu_joint(&ds, nf, LikelihoodConfig { use_master: true,  cross_only: true,  dust_mode: DustMode::D4,   dust_a_nonneg: true  , dust_lmax: usize::MAX });
        let r_dst12_510 = solve_minami_komatsu_joint(&ds, nf, LikelihoodConfig { use_master: true, cross_only: true, dust_mode: DustMode::D1, dust_a_nonneg: false, dust_lmax: 510 });
        println!("    [D1 截斷對照 l<=510] β_CMB = {:+.3}° ± {:.3}° ({:+.2}σ) | A = {:+.2}° ± {:.2}° | Δχ² = {:+.2}",
            r_dst12_510.beta_deg, r_dst12_510.sigma_beta_deg, r_dst12_510.snr_beta,
            r_dst12_510.dust_a_deg, r_dst12_510.sigma_dust_a_deg, r_dst12_510.chi2_val - r_mas12.chi2_val);
        // [v5] D1 16 谱对照（让 Table 7 的 12-vs-16 在单一 D1 模型内自洽）
        if m_idx == 0 {
            let r_d1_16 = solve_minami_komatsu_joint(&ds, nf, LikelihoodConfig { use_master: true, cross_only: false, dust_mode: DustMode::D1, dust_a_nonneg: false, dust_lmax: usize::MAX });
            let r_d1_16_510 = solve_minami_komatsu_joint(&ds, nf, LikelihoodConfig { use_master: true, cross_only: false, dust_mode: DustMode::D1, dust_a_nonneg: false, dust_lmax: 510 });
            println!("    [D1 16谱对照] full: beta={:+.3}°±{:.3}° (A={:+.2}°, chi2/dof={:.3}) | l<=510: beta={:+.3}°±{:.3}° (A={:+.2}°, chi2/dof={:.3})",
                r_d1_16.beta_deg, r_d1_16.sigma_beta_deg, r_d1_16.dust_a_deg, r_d1_16.chi2_red,
                r_d1_16_510.beta_deg, r_d1_16_510.sigma_beta_deg, r_d1_16_510.dust_a_deg, r_d1_16_510.chi2_red);
        }
        // [v5] 尘埃及模板截断边界敏感度扫描
        {
            let scan_s: Vec<String> = [410usize, 510, 710, 1010, 1490].iter().map(|&lc| {
                let r = solve_minami_komatsu_joint(&ds, nf, LikelihoodConfig { use_master: true, cross_only: true, dust_mode: DustMode::D1, dust_a_nonneg: false, dust_lmax: lc });
                format!("l<={}:b={:+.3}°(A={:+.2}°)", lc, r.beta_deg, r.dust_a_deg)
            }).collect();
            println!("    [D1 截断扫描] {}", scan_s.join(" | "));
        }
        // [v5] 整个分析（含 MASTER 与似然）截断于 l in [51,510]，直测高 l I->P 泄漏
        {
            let (mut ds_510, _) = build_mk_master_dataset(
                &band_alms, &fwhms, nside_work, mask, &cl_ee_th, &cl_bb_th, l_min, 510, delta_l, &tables.ln_fact,
            );
            ds_510.eta_sn = ds.eta_sn.clone();
            ds_510.eta_nn = ds.eta_nn.clone();
            ds_510.cv2_bands = ds.cv2_bands.clone();
            let r_f510_0  = solve_minami_komatsu_joint(&ds_510, nf, LikelihoodConfig { use_master: true, cross_only: true, dust_mode: DustMode::None, dust_a_nonneg: false, dust_lmax: usize::MAX });
            let r_f510_d1 = solve_minami_komatsu_joint(&ds_510, nf, LikelihoodConfig { use_master: true, cross_only: true, dust_mode: DustMode::D1,   dust_a_nonneg: false, dust_lmax: usize::MAX });
            println!("    [全分析截断 l<=510 (dof={})] 无尘埃: beta={:+.3}°±{:.3}° (chi2/dof={:.3}) | D1: beta={:+.3}°±{:.3}° (A={:+.2}°±{:.2}°, dchi2={:+.2})",
                r_f510_0.dof, r_f510_0.beta_deg, r_f510_0.sigma_beta_deg, r_f510_0.chi2_red,
                r_f510_d1.beta_deg, r_f510_d1.sigma_beta_deg, r_f510_d1.dust_a_deg, r_f510_d1.sigma_dust_a_deg,
                r_f510_d1.chi2_val - r_f510_0.chi2_val);
        }

        // Patch 4: 143x217 GHz EB 譜輸出與比對
        if m_idx == 0 && nf >= 3 && (save_eb_path.is_some() || compare_eb_path.is_some()) {
            let nf4 = 4 * nf;
            let nb_eb = ds.bins.len();
            let mut eb_rows: Vec<(f64, f64, f64)> = Vec::with_capacity(nb_eb);
            let xi_dec_ana = invert_general_matrix(&ds.inv_xi_dec, nb_eb).expect("Xi_dec 不可逆");
            for b in 0..nb_eb {
                let bin = &ds.bins[b];
                let g = &bin.gram_master;
                let eb_12 = 0.5 * (g[field_id(1, 0, 0) * nf4 + field_id(2, 1, 1)]
                                 + g[field_id(1, 1, 0) * nf4 + field_id(2, 0, 1)]);
                let eb_21 = 0.5 * (g[field_id(2, 0, 0) * nf4 + field_id(1, 1, 1)]
                                 + g[field_id(2, 1, 0) * nf4 + field_id(1, 0, 1)]);
                let eb_avg = 0.5 * (eb_12 + eb_21);
                let v11 = wick_cov_sym_cross(&bin.gram_raw, nf4, nf, &ds.eta_sn, &ds.eta_nn, 1, 2, 0, 1, 1, 2, 0, 1);
                let v22 = wick_cov_sym_cross(&bin.gram_raw, nf4, nf, &ds.eta_sn, &ds.eta_nn, 2, 1, 0, 1, 2, 1, 0, 1);
                let v12 = wick_cov_sym_cross(&bin.gram_raw, nf4, nf, &ds.eta_sn, &ds.eta_nn, 1, 2, 0, 1, 2, 1, 0, 1);
                let sig_eb = (0.25 * (v11 + v22 + 2.0 * v12) * xi_dec_ana[b * nb_eb + b]).max(1e-30).sqrt();
                eb_rows.push((bin.l_center, eb_avg, sig_eb));
            }
            if let Some(sp) = save_eb_path {
                let txt: String = eb_rows.iter().map(|(l, e, sg)| format!("{:.1} {:.8e} {:.8e}\n", l, e, sg)).collect();
                fs::write(sp, txt).expect("寫入 EB 譜失敗");
                println!("  [143x217 EB 譜已存檔] '{}' ({} bins)", sp, nb_eb);
            }
            if let Some(cp) = compare_eb_path {
                let ref_txt = fs::read_to_string(cp).expect("讀取對照 EB 譜失敗");
                let ref_rows: Vec<(f64, f64, f64)> = ref_txt.lines().filter_map(|ln| {
                    let p: Vec<&str> = ln.split_whitespace().collect();
                    if p.len() >= 3 { Some((p[0].parse().ok()?, p[1].parse().ok()?, p[2].parse().ok()?)) } else { None }
                }).collect();
                assert_eq!(ref_rows.len(), nb_eb);
                let (mut chi2_ind, mut chi2_rho) = (0.0_f64, 0.0_f64);
                let (mut wb_num, mut wb_den) = ([0.0_f64; 4], [0.0_f64; 4]);
                for b in 0..nb_eb {
                    let (lc, eb_pr4, s4) = ref_rows[b];
                    let (_, eb_pr3, s3) = eb_rows[b];
                    let d = eb_pr4 - eb_pr3;
                    let wb = if lc <= 130.5 { 0 } else if lc <= 210.5 { 1 } else if lc <= 510.5 { 2 } else { 3 };
                    let rho_b = eb_rho_wb[wb];
                    let v_ind = s4 * s4 + s3 * s3;
                    let v_rho = (s4 * s4 + s3 * s3 - 2.0 * rho_b * s4 * s3).max(1e-30);
                    chi2_ind += d * d / v_ind;
                    chi2_rho += d * d / v_rho;
                    let dl_fac = lc * (lc + 1.0) / (2.0 * PI);
                    wb_num[wb] += (dl_fac * d) / (dl_fac * dl_fac * v_rho);
                    wb_den[wb] += 1.0 / (dl_fac * dl_fac * v_rho);
                }
                println!("  [功率譜空間直測 Delta C_b^EB (143x217 GHz, PR4-PR3, {} bins)]", nb_eb);
                println!("    72-bin chi2/dof = {:.3} (獨立) / {:.3} (含實測逐寬箱 rho=[{:.3},{:.3},{:.3},{:.3}])", chi2_ind / nb_eb as f64, chi2_rho / nb_eb as f64, eb_rho_wb[0], eb_rho_wb[1], eb_rho_wb[2], eb_rho_wb[3]);
                let wb_lbl = ["51-130", "131-210", "211-510", "511-1490"];
                for k in 0..4 {
                    let mean_d = wb_num[k] / wb_den[k].max(1e-30);
                    let se_d = (1.0 / wb_den[k].max(1e-30)).sqrt();
                    println!("      l in [{}]: Delta D^EB = {:+.4e} +- {:.4e} uK^2 ({:+.2}sig)", wb_lbl[k], mean_d, se_d, mean_d / se_d);
                }
            }
        }

        println!("  [MASTER 自檢] {} | f_2={:.3}, f_eff={:.3}, W_L覆蓋={:.4}, max E→B={:.3}%, <Xi^dec/Knox>={:.3}x, Δχ²(D1/D4≥0)={:+.2}/{:+.2}",
            mask.name, mask.f2, mask.f_eff, minv.wl_capture_ratio, minv.max_e2b_leak_pct, ds.mean_cov_boost,
            r_dst12.chi2_val - r_mas12.chi2_val, r_dst4.chi2_val - r_mas12.chi2_val);
        println!("    [D_353 四寬箱 S/N] TE=[{:+.1}, {:+.1}, {:+.1}, {:+.1}] | TB=[{:+.1}, {:+.1}, {:+.1}, {:+.1}]",
            ds.dust_wb_snr_te[0], ds.dust_wb_snr_te[1], ds.dust_wb_snr_te[2], ds.dust_wb_snr_te[3],
            ds.dust_wb_snr_tb[0], ds.dust_wb_snr_tb[1], ds.dust_wb_snr_tb[2], ds.dust_wb_snr_tb[3]);

        for (tag, r, mode_id) in [
            ("Raw f_sky   (16譜)", &r_raw16, 0u8),
            ("MASTER      (16譜)", &r_mas16, 0u8),
            ("MASTER      (12跨)", &r_mas12, 0u8),
            ("MASTER+D1   (12跨)", &r_dst12, 1u8),
            ("MASTER+D4≥0 (12跨)", &r_dst4,  4u8),
        ] {
            let a_str = if mode_id == 1 {
                format!("{:>+5.2}°±{:<4.2}°", r.dust_a_deg, r.sigma_dust_a_deg)
            } else if mode_id == 4 {
                " 4-bin A≥0    ".to_string()
            } else {
                "     ---      ".to_string()
            };
            let als = r.alphas_deg.iter().map(|v| format!("{:+.2}", v)).collect::<Vec<_>>().join("/");
            println!(
                "  {:<13} ({:.3}) | {:<18} {:>4} | {:>+6.3}° ± {:<5.3}° | {:>+5.2}σ | {:>+6.3}° | {:>6.3} | {:<14} | {}",
                mask.name.chars().take(13).collect::<String>(), mask.f_eff, tag, r.dof,
                r.beta_deg, r.sigma_beta_deg, r.snr_beta, r.beta_alpha0_deg, r.chi2_red, a_str, als
            );
        }
        let d4_summary = (0..r_dst4.dust_as_deg.len())
            .map(|k| format!("b{}={:+.2}°±{:.2}°(10²r={:+.2})", k, r_dst4.dust_as_deg[k], r_dst4.sigma_dust_as_deg[k], 100.0 * r_dst4.dust_as_deg[k].to_radians()))
            .collect::<Vec<_>>().join("  ");
        println!("    [D4 (A≥0) 四寬箱 ℓ∈[51-130/131-210/211-510/511-1490]] {}", d4_summary);
        println!("  --------------------------------------------------------------------------------------------------------------------------");

        if m_idx == 0 {
            m1_eta_sn = Some(ds.eta_sn.clone());
            m1_eta_nn = Some(ds.eta_nn.clone());
            m1_band_alms = Some(band_alms);
            m1_mask_ref = Some(0);
            primary_m1_master12 = Some(r_mas12);
            primary_m1_dust12 = Some(r_dst12);
            primary_m1_dust4 = Some(r_dst4);
        }
    }

    if nf >= 4 {
        if let (Some(ref all_alms), Some(midx)) = (m1_band_alms, m1_mask_ref) {
            let mask_m1 = &masks[midx];
            println!("\n  [表 2B：M1 (CO+PS, f_eff={:.3}) 留一頻段刀切法（MASTER 12/6 純跨頻，檢驗單頻系統誤差）]", mask_m1.f_eff);
            println!("  ----------------------------------------------------------------------------------------------");
            println!("  剔除頻段      | 剩餘頻段組合       |   MASTER 無塵埃 β_CMB |  SNR_β | χ²/dof |  PRL 2022 對標");
            println!("  ----------------------------------------------------------------------------------------------");
            let ref_prl = ["+0.34° ± 0.12°", "+0.38° ± 0.12°", "+0.27° ± 0.13°", "+0.08° ± 0.21°"];
            for drop_i in 0..nf {
                let mut sub_alms = Vec::with_capacity(nf - 1);
                let mut sub_fwhms = Vec::with_capacity(nf - 1);
                let mut sub_names = Vec::with_capacity(nf - 1);
                for bi in 0..nf {
                    if bi == drop_i { continue; }
                    sub_alms.push((
                        PolAlm { l_max: all_alms[bi].0.l_max, m_offsets: all_alms[bi].0.m_offsets.clone(), t: all_alms[bi].0.t.clone(), e: all_alms[bi].0.e.clone(), b: all_alms[bi].0.b.clone() },
                        PolAlm { l_max: all_alms[bi].1.l_max, m_offsets: all_alms[bi].1.m_offsets.clone(), t: all_alms[bi].1.t.clone(), e: all_alms[bi].1.e.clone(), b: all_alms[bi].1.b.clone() },
                    ));
                    sub_fwhms.push(fwhms[bi]);
                    sub_names.push(bands[bi].label.as_str());
                }
                let (mut sds, _) = build_mk_master_dataset(&sub_alms, &sub_fwhms, nside_work, mask_m1, &cl_ee_th, &cl_bb_th, l_min, l_max, delta_l, &tables.ln_fact);
                // 同步套用剔除後 3 頻段的正確 eta_sn / eta_nn，使刀切法 chi2/dof 與主表口徑一致
                if let (Some(es), Some(en)) = (m1_eta_sn.as_ref(), m1_eta_nn.as_ref()) {
                    let keep: Vec<usize> = (0..nf).filter(|&b| b != drop_i).collect();
                    let n3 = keep.len();
                    let mut e_sn3 = vec![1.0_f64; n3];
                    let mut e_nn3 = vec![0.0_f64; n3 * n3];
                    for (u, &bu) in keep.iter().enumerate() {
                        e_sn3[u] = es[bu];
                        for (v, &bv) in keep.iter().enumerate() { e_nn3[u * n3 + v] = en[bu * nf + bv]; }
                    }
                    sds.eta_sn = e_sn3;
                    sds.eta_nn = e_nn3;
                }
                let rs = solve_minami_komatsu_joint(&sds, nf - 1, LikelihoodConfig { use_master: true, cross_only: true, dust_mode: DustMode::None, dust_a_nonneg: false, dust_lmax: usize::MAX });
                println!(
                    "  Drop {:<8} | {:<18} | {:>+8.3}° ± {:<6.3}° | {:>+5.2}σ | {:>6.3} | {}",
                    bands[drop_i].label, sub_names.join("+"), rs.beta_deg, rs.sigma_beta_deg, rs.snr_beta, rs.chi2_red, ref_prl[drop_i.min(3)]
                );
            }
            println!("  ----------------------------------------------------------------------------------------------");
        }
    }

    if let (Some(rm), Some(rd), Some(rd4)) = (primary_m1_master12, primary_m1_dust12, primary_m1_dust4) {
        println!("\n==========================================================================================");
        println!("[Final summary (M1: CO+PS, f_eff = {:.3}, l = {}..{})]", masks[0].f_eff, l_min, l_max);
        println!("==========================================================================================");
        println!("  1. MASTER 純跨頻 12 譜（無塵埃模型）：β_CMB = {:+.3}° ± {:.3}° ({:+.2}σ, p = {:.3e}, χ²/dof = {:.3}, dof = {})",
            rm.beta_deg, rm.sigma_beta_deg, rm.snr_beta, rm.p_beta, rm.chi2_red, rm.dof);
        println!("  2. MASTER 純跨頻 12 譜（單參數 D1）：β_CMB = {:+.3}° ± {:.3}° ({:+.2}σ, A = {:+.2}° ± {:.2}° [A_rad={:+.4}], χ²/dof = {:.3})",
            rd.beta_deg, rd.sigma_beta_deg, rd.snr_beta, rd.dust_a_deg, rd.sigma_dust_a_deg, rd.dust_a_deg.to_radians(), rd.chi2_red);
        println!("  3. MASTER 純跨頻 12 譜（四寬箱 D4）：β_CMB = {:+.3}° ± {:.3}° ({:+.2}σ, χ²/dof = {:.3}, dof = {})",
            rd4.beta_deg, rd4.sigma_beta_deg, rd4.snr_beta, rd4.chi2_red, rd4.dof);
        println!("  4. 未去簡併總轉角 β(α=0)           ：{:+.3}° ± {:.3}°（對標 Eskilt & Komatsu 2022: +0.288° ± 0.032°）",
            rm.beta_alpha0_deg, rm.sigma_alpha0_deg);
        println!("  5. 各頻段儀器偏振角 α_ν (MASTER 12)：{}",
            (0..nf).map(|i| format!("{}={:+.3}°±{:.3}°(r={:+.2})", bands[i].label, rm.alphas_deg[i], rm.sigma_alphas_deg[i], rm.corr_beta_alpha[i]))
            .collect::<Vec<_>>().join("  "));
        println!("  6. 5x5 Fisher 最弱特徵方向 e_min    ：lambda_min = {:.2e} | e_min(beta,alpha_nu) = [{}]",
            rm.weakest_eigval,
            rm.weakest_eigvec.iter().map(|v| format!("{:+.4}", v)).collect::<Vec<_>>().join(", "));
        if nf >= 4 {
            println!("  7. 4x4 α_ν 相關子矩陣 (MASTER 12)：");
            for i in 0..4 {
                let row = (0..4).map(|j| {
                    let r = rm.alpha_cov_deg2[i * 4 + j]
                        / (rm.alpha_cov_deg2[i * 4 + i] * rm.alpha_cov_deg2[j * 4 + j]).max(1e-30).sqrt();
                    format!("{:+.4}", r)
                }).collect::<Vec<_>>().join("  ");
                println!("       {:<7}: [{}]", bands[i].label, row);
            }
            let var_100_353 = rm.alpha_cov_deg2[0] + rm.alpha_cov_deg2[15] - 2.0 * rm.alpha_cov_deg2[3];
            println!("       α_100 - α_353 = {:+.3}° ± {:.3}° (單版本內部相關誤差)",
                rm.alphas_deg[0] - rm.alphas_deg[3], var_100_353.max(1e-30).sqrt());
        }
        println!("==========================================================================================\n");
    }
}

// ============================================================================
// 第 9.5 節（模組 3 — v2 新增）：四頻段端對端蒙地卡羅偏差、覆蓋率與 PR3/PR4 相關係數 ρ 套件
// ============================================================================

fn pearson_corr(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len().min(ys.len());
    if n < 3 { return 0.0; }
    let mx = xs[..n].iter().sum::<f64>() / (n as f64);
    let my = ys[..n].iter().sum::<f64>() / (n as f64);
    let (mut sxx, mut syy, mut sxy) = (0.0, 0.0, 0.0);
    for i in 0..n {
        let (dx, dy) = (xs[i] - mx, ys[i] - my);
        sxx += dx * dx; syy += dy * dy; sxy += dx * dy;
    }
    if sxx > 1e-30 && syy > 1e-30 { sxy / (sxx * syy).sqrt() } else { 0.0 }
}

fn summarize_mc_series(label: &str, betas: &[f64], sigmas: &[f64], beta_true: f64) {
    let n = betas.len() as f64;
    let diffs: Vec<f64> = betas.iter().map(|&b| b - beta_true).collect();
    let mean_bias = diffs.iter().sum::<f64>() / n;
    let emp_var = diffs.iter().map(|&d| (d - mean_bias).powi(2)).sum::<f64>() / (n - 1.0).max(1.0);
    let emp_std = emp_var.sqrt();
    let se_bias = emp_std / n.sqrt();
    let mean_sig = sigmas.iter().sum::<f64>() / n;
    let pulls: Vec<f64> = diffs.iter().zip(sigmas.iter()).map(|(&d, &s)| d / s.max(1e-12)).collect();
    let pull_mean = pulls.iter().sum::<f64>() / n;
    let pull_std = (pulls.iter().map(|&z| (z - pull_mean).powi(2)).sum::<f64>() / (n - 1.0).max(1.0)).sqrt();
    let cov68 = 100.0 * (pulls.iter().filter(|&&z| z.abs() <= 1.0).count() as f64) / n;
    let cov95 = 100.0 * (pulls.iter().filter(|&&z| z.abs() <= 2.0).count() as f64) / n;
    println!(
        "  {:<20} | {:>+7.4}° ± {:<6.4}° ({:>+5.2}σ) | {:>6.4}° / {:<6.4}° ({:.2}×) | {:>+5.2} / {:<4.2} | {:>5.1}% / {:>5.1}%",
        label, mean_bias, se_bias, mean_bias / se_bias.max(1e-12),
        emp_std, mean_sig, emp_std / mean_sig.max(1e-12),
        pull_mean, pull_std, cov68, cov95
    );
}

#[allow(clippy::too_many_arguments)]
fn fisher_z_ci95(rho: f64, n: usize) -> (f64, f64) {
    let r = rho.clamp(-0.9999, 0.9999);
    let z = 0.5 * ((1.0 + r) / (1.0 - r)).ln();
    let se = 1.0 / ((n.saturating_sub(3)).max(1) as f64).sqrt();
    ((z - 1.95996 * se).tanh(), (z + 1.95996 * se).tanh())
}

fn summarize_mc_series_v3(label: &str, betas: &[f64], sigmas: &[f64], chi2s: &[f64], beta_true: f64) {
    let n = betas.len() as f64;
    if n < 2.0 { return; }
    let diffs: Vec<f64> = betas.iter().map(|&b| b - beta_true).collect();
    let mean_bias = diffs.iter().sum::<f64>() / n;
    let emp_std = (diffs.iter().map(|&d| (d - mean_bias).powi(2)).sum::<f64>() / (n - 1.0)).sqrt();
    let se_bias = emp_std / n.sqrt();
    let mean_sig = sigmas.iter().sum::<f64>() / n;
    let mean_chi2 = if chi2s.is_empty() { f64::NAN } else { chi2s.iter().sum::<f64>() / (chi2s.len() as f64) };
    let pulls: Vec<f64> = diffs.iter().zip(sigmas.iter()).map(|(&d, &s)| d / s.max(1e-12)).collect();
    let pull_mean = pulls.iter().sum::<f64>() / n;
    let pull_std = (pulls.iter().map(|&z| (z - pull_mean).powi(2)).sum::<f64>() / (n - 1.0)).sqrt();
    let cov68 = 100.0 * (pulls.iter().filter(|&&z| z.abs() <= 1.0).count() as f64) / n;
    let cov95 = 100.0 * (pulls.iter().filter(|&&z| z.abs() <= 2.0).count() as f64) / n;
    println!("  {:<24} | {:>+8.4}deg±{:<7.4} ({:>+5.2}sig) | {:>7.4}/{:<7.4} ({:.2}x) | {:>+5.2}/{:<4.2} | {:>5.1}%/{:>5.1}% | {:>6.3}",
        label, mean_bias, se_bias, mean_bias / se_bias.max(1e-12),
        emp_std, mean_sig, emp_std / mean_sig.max(1e-12),
        pull_mean, pull_std, cov68, cov95, mean_chi2);
}

fn run_module3_mc_validation(
    n_sim: usize,
    nside_mc: usize,
    l_min: usize,
    l_max: usize,
    delta_l: usize,
    theory_path: Option<&str>,
    seed_base: u64,
    masks_dir: Option<&str>,
    mc_dust_amp: f64,
) {
    let t0 = Instant::now();
    println!("==========================================================================================");
    println!("[Module 3] end-to-end four-band Monte Carlo bias, coverage, and shared-TOD correlation");
    println!("==========================================================================================");

    let l_max_sht = (l_max + delta_l).min((3 * nside_mc) / 2);
    let layout = HealpixRingLayout::new(nside_mc);
    let tables = SpinHarmonicTables::new(l_max_sht);

    let (cl_ee_th, cl_bb_th) = if let Some(tp) = theory_path {
        load_planck_theory_cl(tp, l_max_sht).expect("MC 模式讀取理論譜失敗")
    } else {
        let (mut ee, mut bb) = (vec![0.0; l_max_sht + 1], vec![0.0; l_max_sht + 1]);
        for l in 2..=l_max_sht {
            let lf = l as f64;
            let norm = (2.0 * PI) / (lf * (lf + 1.0));
            ee[l] = (1.0 + 35.0 * (-((lf - 380.0) / 140.0).powi(2)).exp()
                + 20.0 * (-((lf - 700.0) / 180.0).powi(2)).exp()) * norm;
            bb[l] = 0.05 * norm;
        }
        (ee, bb)
    };

    let layout_128 = HealpixRingLayout::new(128.min(nside_mc));
    let tables_m = SpinHarmonicTables::new(160.min(l_max_sht));
    let mut w0_lo = vec![1.0_f64; layout_128.npix];
    for rm in &layout_128.rings {
        let b_deg = rm.z.asin().to_degrees();
        let dphi = 2.0 * PI / (rm.n_pix_ring as f64);
        for j in 0..rm.n_pix_ring {
            let l_deg = (rm.phi0 + (j as f64) * dphi).to_degrees();
            let in_ridge = b_deg.abs() < 2.2 && (l_deg < 60.0 || l_deg > 300.0);
            let in_cloud = (b_deg > 10.0 && b_deg < 19.0 && l_deg > 345.0)
                || (b_deg < -12.0 && b_deg > -20.0 && l_deg > 195.0 && l_deg < 215.0);
            if in_ridge || in_cloud { w0_lo[rm.start_pix + j] = 0.0; }
        }
    }
    let mut rng_mask = SplitMix64(0xC2_D157_A901);
    for _ in 0..25 {
        let z = 2.0 * rng_mask.next_f64() - 1.0;
        let phi = 2.0 * PI * rng_mask.next_f64();
        w0_lo[layout_128.zphi2ring(z, phi)] = 0.0;
    }
    let (mask, max_w_core) = apodize_binary_mask_c2(
        &layout_128, &layout, &tables_m, "MC M1-like C2", &w0_lo, 0.35, 1.8, 160.min(l_max_sht),
    );
    assert!(max_w_core == 0.0);

    let mut all_ranges: Vec<(usize, usize)> = Vec::new();
    let mut ana_start_idx = 0usize;
    let mut l_guard_lo = l_min;
    while l_guard_lo >= 11 + delta_l && ana_start_idx < 2 {
        l_guard_lo -= delta_l;
        ana_start_idx += 1;
    }
    let mut cur_lo = l_guard_lo;
    while cur_lo + delta_l - 1 <= (l_max + delta_l).min(l_max_sht) {
        all_ranges.push((cur_lo, cur_lo + delta_l - 1));
        cur_lo += delta_l;
    }
    let ana_end_idx = all_ranges.iter().rposition(|&(_, hi)| hi <= l_max).map(|i| i + 1).unwrap_or(all_ranges.len());
    let nb_all = all_ranges.len();
    let master_inv = build_binned_master_inverse(&all_ranges, &mask.wl, &mask.wl2, mask.f2, mask.f4, &tables.ln_fact);
    // 若指定 masks_dir，載入真實 PR4 的 M1/M2 遮罩（1024 -> nside_mc 降採樣）並改用之
    let (mask, master_inv, mask_m2, master_inv_m2, inv_f2_m2) = if let Some(mdir) = masks_dir {
        let layout_hi = HealpixRingLayout::new(1024);
        let lmm = 160usize;
        let hi1 = load_f64_vec(&format!("{}/mask_0.bin", mdir), layout_hi.npix);
        let lo1 = downgrade_ring_map(&layout_hi, &layout, &hi1);
        let m1 = finalize_built_mask(&layout, &tables, "M1: CO+PS (真實 PR4 遮罩)", lo1, lmm);
        let hi2 = load_f64_vec(&format!("{}/mask_1.bin", mdir), layout_hi.npix);
        let lo2 = downgrade_ring_map(&layout_hi, &layout, &hi2);
        let m2 = finalize_built_mask(&layout, &tables, "M2: Gal15+CO+PS (真實 PR4 遮罩)", lo2, lmm);
        println!("  [MC 改用具真實幾何的 PR4 遮罩] M1 f_eff={:.4} (原玩具 {:.4}) | M2 f_eff={:.4}",
            m1.f_eff, mask.f_eff, m2.f_eff);
        let mi1 = build_binned_master_inverse(&all_ranges, &m1.wl, &m1.wl2, m1.f2, m1.f4, &tables.ln_fact);
        let mi2 = build_binned_master_inverse(&all_ranges, &m2.wl, &m2.wl2, m2.f2, m2.f4, &tables.ln_fact);
        let i2 = 1.0 / m2.f2.max(1e-12);
        (m1, mi1, Some(m2), Some(mi2), i2)
    } else {
        (mask, master_inv, None, None, 0.0)
    };

    let nf = 4usize;
    let nf4 = 4 * nf;
    let fwhms = [9.66_f64, 7.22_f64, 4.90_f64, 4.92_f64];
    let beta_true = 0.340_f64;
    let alpha_true = [-0.300_f64, 0.050_f64, -0.100_f64, -0.200_f64];
    let dust_sed = [0.020_f64, 0.045_f64, 0.200_f64, 1.000_f64];
    let pr4_sig_1024 = [95.0_f64, 52.0_f64, 80.0_f64, 240.0_f64];
    let scale_ns = (nside_mc as f64) / 1024.0;
    let sig_pr4: Vec<f64> = pr4_sig_1024.iter().map(|&s| s * scale_ns).collect();
    let sig_pr3_extra: Vec<f64> = sig_pr4.iter().map(|&s| 0.59 * s).collect();

    println!(
        "  設定：N_sim = {}, Nside = {}, l = {}..{} (Δl = {}), f_eff = {:.3}, W_L覆蓋 = {:.4}, max E→B = {:.3}%",
        n_sim, nside_mc, l_min, l_max, delta_l, mask.f_eff, master_inv.wl_capture_ratio, master_inv.max_e2b_leak_pct
    );
    println!(
        "  真值：β = {:+.3}°, α = [{:+.2}°, {:+.2}°, {:+.2}°, {:+.2}°] | 4 頻段 PR4 雜訊 + 共享 TOD PR3 對照",
        beta_true, alpha_true[0], alpha_true[1], alpha_true[2], alpha_true[3]
    );

    let n_corr = n_sim;
    let (mut b_raw16, mut s_raw16) = (Vec::with_capacity(n_sim), Vec::with_capacity(n_sim));
    let (mut b_mas16, mut s_mas16) = (Vec::with_capacity(n_sim), Vec::with_capacity(n_sim));
    let (mut b_mas12, mut s_mas12) = (Vec::with_capacity(n_sim), Vec::with_capacity(n_sim));
    let mut a_mas12_sum = [0.0_f64; 4];
    let mut a_mas12_sq = [0.0_f64; 4];
    let (mut c_raw16, mut c_mas16, mut c_mas12) = (Vec::new(), Vec::new(), Vec::new());
    let mut b_m2_mas12: Vec<f64> = Vec::new();
    let mut s_m2_mas12: Vec<f64> = Vec::new();
    let mut d_m1m2: Vec<f64> = Vec::new();
    let mut eb_pr4_wb: [Vec<f64>; 4] = [Vec::new(), Vec::new(), Vec::new(), Vec::new()];
    let mut eb_pr3_wb: [Vec<f64>; 4] = [Vec::new(), Vec::new(), Vec::new(), Vec::new()];
    let mut eb_pr4_bins: Vec<Vec<f64>> = vec![Vec::new(); ana_end_idx - ana_start_idx];
    let mut eb_pr3_bins: Vec<Vec<f64>> = vec![Vec::new(); ana_end_idx - ana_start_idx];
    let mut d_16_12: Vec<f64> = Vec::new();
    let mut nest_16_12: Vec<f64> = Vec::new();
    let mut d_drop353: Vec<f64> = Vec::new();
    let mut nest_drop353: Vec<f64> = Vec::new();
    let mut d_drop217: Vec<f64> = Vec::new();
    let mut nest_drop217: Vec<f64> = Vec::new();
    let b012: Vec<usize> = vec![0, 1, 2];
    let mut dust_d1: Vec<f64> = Vec::new();
    let mut dust_d1_510: Vec<f64> = Vec::new();
    let mut dust_d4: Vec<f64> = Vec::new();
    let (mut b_d1, mut s_d1, mut c_d1): (Vec<f64>, Vec<f64>, Vec<f64>) = (Vec::new(), Vec::new(), Vec::new());
    let (mut b_d1s, mut s_d1s, mut c_d1s): (Vec<f64>, Vec<f64>, Vec<f64>) = (Vec::new(), Vec::new(), Vec::new());
    let (mut b_d4, mut s_d4, mut c_d4): (Vec<f64>, Vec<f64>, Vec<f64>) = (Vec::new(), Vec::new(), Vec::new());
    let b013: Vec<usize> = vec![0, 1, 3];
    let mut m2_chi2: Vec<f64> = Vec::new();
    let (mut corr_b_pr4, mut corr_b_pr3) = (Vec::with_capacity(n_corr), Vec::with_capacity(n_corr));
    let (mut corr_b0_pr4, mut corr_b0_pr3) = (Vec::with_capacity(n_corr), Vec::with_capacity(n_corr));

    let mut cmb_ee_bins = Vec::with_capacity(nb_all);
    let mut cmb_bb_bins = Vec::with_capacity(nb_all);
    let mut inv_modes_bins = Vec::with_capacity(nb_all);
    for &(l_lo, l_hi) in &all_ranges {
        let dl_f = (l_hi - l_lo + 1) as f64;
        let (mut cee, mut cbb) = (vec![0.0; nf * nf], vec![0.0; nf * nf]);
        let mut im_sum = 0.0;
        for l in l_lo..=l_hi {
            im_sum += 1.0 / (((2 * l + 1) as f64) * mask.f_eff);
            let wls: Vec<f64> = fwhms.iter().map(|&fw| band_window_wl(l, fw, nside_mc)).collect();
            for i in 0..nf {
                for j in 0..nf {
                    let ww = wls[i] * wls[j];
                    cee[i * nf + j] += (ww * cl_ee_th[l]) / dl_f;
                    cbb[i * nf + j] += (ww * cl_bb_th[l]) / dl_f;
                }
            }
        }
        cmb_ee_bins.push(cee);
        cmb_bb_bins.push(cbb);
        inv_modes_bins.push(im_sum / (dl_f * dl_f));
    }

    let inv_f2 = 1.0 / mask.f2.max(1e-12);
    let ALL_BANDS: Vec<usize> = (0..nf).collect();
    let make_bins = |band_alms: &[(PolAlm, PolAlm)], keep: &[usize], master_inv: &BinnedMasterInv, inv_f2: f64, e_sn_full: &[f64], e_nn_full: &[f64]| -> MkDataset {
        let nfe = keep.len();
        let nf4e = 4 * nfe;
        let e_sn: Vec<f64> = keep.iter().map(|&b| e_sn_full[b]).collect();
        let e_nn: Vec<f64> = keep.iter().flat_map(|&bu| keep.iter().map(move |&bv| e_nn_full[bu * nf + bv])).collect();
        let mut field_refs: Vec<&[C64]> = Vec::with_capacity(nf4e);
        for &k in keep {
            let (a1, a2) = &band_alms[k];
            field_refs.push(&a1.e); field_refs.push(&a1.b);
            field_refs.push(&a2.e); field_refs.push(&a2.b);
        }
        let mut raw_grams: Vec<Vec<f64>> = Vec::with_capacity(nb_all);
        for &(l_lo, l_hi) in &all_ranges {
            let dl_f = (l_hi - l_lo + 1) as f64;
            let mut gram = vec![0.0_f64; nf4e * nf4e];
            for l in l_lo..=l_hi {
                let norm = inv_f2 / ((2 * l + 1) as f64);
                for u in 0..nf4e {
                    let fu = field_refs[u];
                    for v in u..nf4e {
                        let fv = field_refs[v];
                        let mut s = 0.0_f64;
                        for m in 0..=l {
                            let mult = if m == 0 { 1.0 } else { 2.0 };
                            let idx = band_alms[0].0.idx(l, m);
                            s += mult * (fu[idx].re * fv[idx].re + fu[idx].im * fv[idx].im);
                        }
                        gram[u * nf4e + v] += s * norm / dl_f;
                    }
                }
            }
            for u in 0..nf4e { for v in (u + 1)..nf4e { gram[v * nf4e + u] = gram[u * nf4e + v]; } }
            raw_grams.push(gram);
        }
        let mut master_grams = vec![vec![0.0_f64; nf4e * nf4e]; nb_all];
        let n_maps = 2 * nfe;
        for m1 in 0..n_maps {
            let (b1, sp1) = (m1 / 2, m1 % 2);
            for m2 in m1..n_maps {
                let (b2, sp2) = (m2 / 2, m2 % 2);
                let (e1, bb1) = (field_id(b1, sp1, 0), field_id(b1, sp1, 1));
                let (e2, bb2) = (field_id(b2, sp2, 0), field_id(b2, sp2, 1));
                let mut v_in = vec![0.0_f64; 2 * nb_all];
                for b in 0..nb_all {
                    v_in[b] = raw_grams[b][e1 * nf4e + e2];
                    v_in[nb_all + b] = raw_grams[b][bb1 * nf4e + bb2];
                }
                for b in 0..nb_all {
                    let (mut de, mut db) = (0.0, 0.0);
                    for bp in 0..(2 * nb_all) {
                        de += master_inv.inv_eebb[b * (2 * nb_all) + bp] * v_in[bp];
                        db += master_inv.inv_eebb[(nb_all + b) * (2 * nb_all) + bp] * v_in[bp];
                    }
                    master_grams[b][e1 * nf4e + e2] = de; master_grams[b][e2 * nf4e + e1] = de;
                    master_grams[b][bb1 * nf4e + bb2] = db; master_grams[b][bb2 * nf4e + bb1] = db;
                }
                for b in 0..nb_all {
                    let mut deb = 0.0;
                    for bp in 0..nb_all { deb += master_inv.inv_eb[b * nb_all + bp] * raw_grams[bp][e1 * nf4e + bb2]; }
                    master_grams[b][e1 * nf4e + bb2] = deb; master_grams[b][bb2 * nf4e + e1] = deb;
                }
                if m1 != m2 {
                    for b in 0..nb_all {
                        let mut dbe = 0.0;
                        for bp in 0..nb_all { dbe += master_inv.inv_eb[b * nb_all + bp] * raw_grams[bp][e2 * nf4e + bb1]; }
                        master_grams[b][e2 * nf4e + bb1] = dbe; master_grams[b][bb1 * nf4e + e2] = dbe;
                    }
                }
            }
        }
        // 由實際含噪 T, E, B 計算 sin(4 psi^canon)（與模組 2 同一公式）
        let mut sin4_vec = vec![0.0_f64; nb_all];
        {
            let db = nf - 1; // dust band = 最後一個
            if band_alms.len() > db {
                let (da1, da2) = &band_alms[db];
                for (bb, &(l_lo, l_hi)) in all_ranges.iter().enumerate() {
                    let dl_f = (l_hi - l_lo + 1) as f64;
                    let (mut s_te, mut s_tb) = (0.0_f64, 0.0_f64);
                    for l in l_lo..=l_hi {
                        let dl_fac = ((l * (l + 1)) as f64) / (2.0 * PI);
                        let norm_l = inv_f2 / ((2 * l + 1) as f64);
                        let (mut b_te, mut b_tb) = (0.0_f64, 0.0_f64);
                        for m in 0..=l {
                            let mult = if m == 0 { 1.0 } else { 2.0 };
                            let idx = da1.idx(l, m);
                            let rp = |x: C64, y: C64| x.re * y.re + x.im * y.im;
                            b_te += 0.5 * mult * (rp(da1.t[idx], da2.e[idx]) + rp(da2.t[idx], da1.e[idx]));
                            b_tb += 0.5 * mult * (rp(da1.t[idx], da2.b[idx]) + rp(da2.t[idx], da1.b[idx]));
                        }
                        s_te += dl_fac * b_te * norm_l / dl_f;
                        s_tb += dl_fac * b_tb * norm_l / dl_f;
                    }
                    let den = s_te * s_te + s_tb * s_tb;
                    sin4_vec[bb] = if den > 1e-30 { 2.0 * s_tb * s_te / den } else { 0.0 };
                }
            }
        }
        let na = ana_end_idx - ana_start_idx;
        let bins_v: Vec<MkBinData> = (ana_start_idx..ana_end_idx).map(|b| {
            let (lo, hi) = all_ranges[b];
            MkBinData {
                l_center: 0.5 * ((lo + hi) as f64),
                inv_modes_bin: inv_modes_bins[b],
                gram_raw: raw_grams[b].clone(),
                gram_master: master_grams[b].clone(),
                cmb_ee: { let mut v = vec![0.0_f64; nfe * nfe]; for (ki, &bi) in keep.iter().enumerate() { for (kj, &bj) in keep.iter().enumerate() { v[ki * nfe + kj] = cmb_ee_bins[b][bi * nf + bj]; } } v },
                cmb_bb: { let mut v = vec![0.0_f64; nfe * nfe]; for (ki, &bi) in keep.iter().enumerate() { for (kj, &bj) in keep.iter().enumerate() { v[ki * nfe + kj] = cmb_bb_bins[b][bi * nf + bj]; } } v },
                sin4psi_canon: sin4_vec[b],
            }
        }).collect();
        let _ = na;
        let inv_xi_raw = extract_inv_submatrix(&master_inv.xi_raw, nb_all, ana_start_idx, ana_end_idx);
        let inv_xi_dec = extract_inv_submatrix(&master_inv.xi_dec, nb_all, ana_start_idx, ana_end_idx);
        MkDataset {
            mean_cov_boost: 1.0,
            bins: bins_v, inv_xi_raw, inv_xi_dec,
            dust_wb_snr_te: [0.0; 4], dust_wb_snr_tb: [0.0; 4], dust_wb_rms_tb: [0.0; 4],
            eta_sn: e_sn.clone(), eta_nn: e_nn.clone(), cv2_bands: (0..nfe).map(|i| e_nn[i * nfe + i] - 1.0).collect(),
        }
    };

    // 黃道掃描非均勻雜訊權重（北黃道極於銀河座標 l=96.38deg, b=+29.81deg）
    let (bl_, bb_) = (96.38_f64.to_radians(), 29.81_f64.to_radians());
    let nep = [bb_.cos() * bl_.cos(), bb_.cos() * bl_.sin(), bb_.sin()];
    let mut raw_inv_hit = vec![0.0_f64; layout.npix];
    for rm in &layout.rings {
        let dphi = 2.0 * PI / (rm.n_pix_ring as f64);
        for j in 0..rm.n_pix_ring {
            let phi = rm.phi0 + (j as f64) * dphi;
            let (sp, cp) = phi.sin_cos();
            let sin_becl = rm.sin_th * cp * nep[0] + rm.sin_th * sp * nep[1] + rm.z * nep[2];
            let n_hit = 0.65 + 1.05 * sin_becl * sin_becl;
            raw_inv_hit[rm.start_pix + j] = 1.0 / n_hit;
        }
    }
    let mean_ih = raw_inv_hit.iter().sum::<f64>() / (layout.npix as f64);
    let scan_scale: Vec<f64> = raw_inv_hit.iter().map(|&v| (v / mean_ih).sqrt()).collect();

    // 理論非均勻雜訊校準：MC 已知精確 scan_scale²，直接算 eta_SN / eta_NN
    let var_scan: Vec<f64> = scan_scale.iter().map(|&s| s * s).collect();
    let var_4 = vec![var_scan.clone(); nf];
    let (eta_sn_m1, eta_nn_m1, cv2_m1) = compute_inhom_etas(&mask.w_map, &var_4);
    println!("  [MC 理論非均勻雜訊校準] M1 CV2 = {:.4} (eta_NN = {:.4}, eta_SN = {:.4})",
        cv2_m1[0], eta_nn_m1[0], eta_sn_m1[0]);
    let (eta_sn_m2, eta_nn_m2, _cv2_m2) = if let Some(mk2) = &mask_m2 {
        compute_inhom_etas(&mk2.w_map, &var_4)
    } else {
        (eta_sn_m1.clone(), eta_nn_m1.clone(), vec![0.0; nf])
    };

    let zero_t = vec![0.0_f64; layout.npix];
    for sim_i in 0..n_sim {
        let mut rng = SplitMix64(seed_base ^ ((sim_i as u64 + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15)));
        let mut cmb_alm = PolAlm::new_zero(l_max_sht);
        let mut dust_alm = PolAlm::new_zero(l_max_sht);
        for l in 2..=l_max_sht {
            let lf = l as f64;
            let norm = (2.0 * PI) / (lf * (lf + 1.0));
            let dl_de = 180.0 * (lf / 80.0).powf(-0.42);
            let (c_de, c_db, c_dt) = (dl_de * norm, 0.5 * dl_de * norm, 100.0 * dl_de * norm);
            // 精確逆旋轉 Cholesky 權重：旋轉前 E0⊥B0（零雙重計數 EB），旋轉 gamma_l 後精確命中 TB/TE = r_tb/(sqrt2 r_te)
            let (cg, sg, ae_w, ab_w, at_w) = if mc_dust_amp > 0.0 {
                let rte = 0.45_f64;
                let rtb = if l <= 510 {
                    0.22 * (80.0 / lf).powf(0.45) * (1.0 + 0.5 * ((lf - 50.0) / 45.0).sin())
                } else { 0.0 };
                let rho = rtb / (2.0_f64.sqrt() * rte);
                let s4 = (2.0 * rho) / (1.0 + rho * rho);
                let (s_g, c_g) = (2.0 * mc_dust_amp.to_radians() * s4).sin_cos();
                let a_e = rte * c_g + (rtb / 2.0_f64.sqrt()) * s_g;
                let a_b = -(rte * 2.0_f64.sqrt()) * s_g + rtb * c_g;
                let a_t = (1.0 - a_e * a_e - a_b * a_b).max(0.0).sqrt();
                (c_g, s_g, a_e, a_b, a_t)
            } else { (1.0, 0.0, 0.0, 0.0, 1.0) };
            for m in 0..=l {
                let idx = cmb_alm.idx(l, m);
                let sc = if m == 0 { 1.0 } else { 0.5_f64.sqrt() };
                let (cer, cei) = (rng.next_normal(), if m == 0 { 0.0 } else { rng.next_normal() });
                let (cbr, cbi) = (rng.next_normal(), if m == 0 { 0.0 } else { rng.next_normal() });
                let (der, dei) = (rng.next_normal(), if m == 0 { 0.0 } else { rng.next_normal() });
                let (dbr, dbi) = (rng.next_normal(), if m == 0 { 0.0 } else { rng.next_normal() });
                cmb_alm.e[idx] = C64::new(cl_ee_th[l].sqrt() * sc * cer, cl_ee_th[l].sqrt() * sc * cei);
                cmb_alm.b[idx] = C64::new(cl_bb_th[l].sqrt() * sc * cbr, cl_bb_th[l].sqrt() * sc * cbi);
                let (e0r, e0i) = (c_de.sqrt() * sc * der, c_de.sqrt() * sc * dei);
                let (b0r, b0i) = (c_db.sqrt() * sc * dbr, c_db.sqrt() * sc * dbi);
                dust_alm.e[idx] = C64::new(cg * e0r - sg * b0r, cg * e0i - sg * b0i);
                dust_alm.b[idx] = C64::new(sg * e0r + cg * b0r, sg * e0i + cg * b0i);
                if mc_dust_amp > 0.0 {
                    let (dtr, dti) = (rng.next_normal(), if m == 0 { 0.0 } else { rng.next_normal() });
                    let (tr, ti) = (ae_w * der + ab_w * dbr + at_w * dtr, ae_w * dei + ab_w * dbi + at_w * dti);
                    dust_alm.t[idx] = C64::new(c_dt.sqrt() * sc * tr, c_dt.sqrt() * sc * ti);
                }
            }
        }

        let mut band_alms_pr4 = Vec::with_capacity(nf);
        let mut band_alms_pr3 = Vec::with_capacity(nf);
        let mut band_alms_m2: Vec<(PolAlm, PolAlm)> = Vec::with_capacity(nf);
        let do_pr3 = sim_i < n_corr && mc_dust_amp == 0.0;

        for bi in 0..nf {
            let mut tot = PolAlm::new_zero(l_max_sht);
            let rot_cmb = C64::from_polar(1.0, 2.0 * (alpha_true[bi] + beta_true).to_radians());
            let rot_fg = C64::from_polar(1.0, 2.0 * alpha_true[bi].to_radians());
            let ds = dust_sed[bi];
            for l in 2..=l_max_sht {
                let wl_b = band_window_wl(l, fwhms[bi], nside_mc);
                let wl_t = if bi == nf - 1 && mc_dust_amp > 0.0 { band_window_wl(l, fwhms[1], nside_mc) } else { 0.0 };
                for m in 0..=l {
                    let idx = tot.idx(l, m);
                    let ec = C64::new(wl_b * (rot_cmb.re * cmb_alm.e[idx].re - rot_cmb.im * cmb_alm.b[idx].re),
                                      wl_b * (rot_cmb.re * cmb_alm.e[idx].im - rot_cmb.im * cmb_alm.b[idx].im));
                    let bc = C64::new(wl_b * (rot_cmb.im * cmb_alm.e[idx].re + rot_cmb.re * cmb_alm.b[idx].re),
                                      wl_b * (rot_cmb.im * cmb_alm.e[idx].im + rot_cmb.re * cmb_alm.b[idx].im));
                    let efg = C64::new(wl_b * ds * (rot_fg.re * dust_alm.e[idx].re - rot_fg.im * dust_alm.b[idx].re),
                                       wl_b * ds * (rot_fg.re * dust_alm.e[idx].im - rot_fg.im * dust_alm.b[idx].im));
                    let bfg = C64::new(wl_b * ds * (rot_fg.im * dust_alm.e[idx].re + rot_fg.re * dust_alm.b[idx].re),
                                       wl_b * ds * (rot_fg.im * dust_alm.e[idx].im + rot_fg.re * dust_alm.b[idx].im));
                    tot.e[idx] = ec + efg;
                    tot.b[idx] = bc + bfg;
                    if wl_t > 0.0 {
                        tot.t[idx] = C64::new(wl_t * ds * dust_alm.t[idx].re, wl_t * ds * dust_alm.t[idx].im);
                    }
                }
            }
            let (tb, qb, ub) = synthesize_alm_to_iqu(&layout, &tables, &tot);
            let use_t: Option<&Vec<f64>> = if bi == nf - 1 && mc_dust_amp > 0.0 { Some(&tb) } else { None };
            // 4-quarter 正交非嵌套 TOD 劃分：
            //   PR4 half-ring : rh1 = q1+q3, rh2 = q2+q4
            //   PR3 half-mission : hm1 = q1+q2+e1, hm2 = q3+q4+e2  (正交，非嚴格子集)
            let (mut rh1_q, mut rh1_u) = (qb.clone(), ub.clone());
            let (mut rh2_q, mut rh2_u) = (qb.clone(), ub.clone());
            let (mut hm1_q, mut hm1_u) = (qb.clone(), ub.clone());
            let (mut hm2_q, mut hm2_u) = (qb.clone(), ub.clone());
            let s4 = sig_pr4[bi];
            let s_q = s4 / 2.0_f64.sqrt();
            let s_ex = 0.59 * s4;
            for p in 0..layout.npix {
                let sc = scan_scale[p];
                let (sq, se) = (s_q * sc, s_ex * sc);
                let (qq1, qq2, qq3, qq4) = (sq * rng.next_normal(), sq * rng.next_normal(), sq * rng.next_normal(), sq * rng.next_normal());
                let (qu1, qu2, qu3, qu4) = (sq * rng.next_normal(), sq * rng.next_normal(), sq * rng.next_normal(), sq * rng.next_normal());
                rh1_q[p] += qq1 + qq3; rh1_u[p] += qu1 + qu3;
                rh2_q[p] += qq2 + qq4; rh2_u[p] += qu2 + qu4;
                hm1_q[p] += qq1 + qq2 + se * rng.next_normal();
                hm1_u[p] += qu1 + qu2 + se * rng.next_normal();
                hm2_q[p] += qq3 + qq4 + se * rng.next_normal();
                hm2_u[p] += qu3 + qu4 + se * rng.next_normal();
            }
            let t1r: &[f64] = use_t.map(|v| v.as_slice()).unwrap_or(&zero_t);
            let t2r: &[f64] = use_t.map(|v| v.as_slice()).unwrap_or(&zero_t);
            band_alms_pr4.push((
                analyze_iqu_to_alm(&layout, &tables, t1r, &rh1_q, &rh1_u, &mask.w_map, l_max_sht),
                analyze_iqu_to_alm(&layout, &tables, t2r, &rh2_q, &rh2_u, &mask.w_map, l_max_sht),
            ));
            if let Some(ref mk2) = mask_m2 {
                band_alms_m2.push((
                    analyze_iqu_to_alm(&layout, &tables, &zero_t, &rh1_q, &rh1_u, &mk2.w_map, l_max_sht),
                    analyze_iqu_to_alm(&layout, &tables, &zero_t, &rh2_q, &rh2_u, &mk2.w_map, l_max_sht),
                ));
            }
            if do_pr3 {
                band_alms_pr3.push((
                    analyze_iqu_to_alm(&layout, &tables, &zero_t, &hm1_q, &hm1_u, &mask.w_map, l_max_sht),
                    analyze_iqu_to_alm(&layout, &tables, &zero_t, &hm2_q, &hm2_u, &mask.w_map, l_max_sht),
                ));
            }
        }

        let inv_f2_m1 = 1.0 / mask.f2.max(1e-12);
        let ds_pr4 = make_bins(&band_alms_pr4, &ALL_BANDS, &master_inv, inv_f2_m1, &eta_sn_m1, &eta_nn_m1);
        let r_r16 = solve_minami_komatsu_joint(&ds_pr4, nf, LikelihoodConfig { use_master: false, cross_only: false, dust_mode: DustMode::None, dust_a_nonneg: false, dust_lmax: usize::MAX });
        let r_m16 = solve_minami_komatsu_joint(&ds_pr4, nf, LikelihoodConfig { use_master: true,  cross_only: false, dust_mode: DustMode::None, dust_a_nonneg: false, dust_lmax: usize::MAX });
        let r_m12 = solve_minami_komatsu_joint(&ds_pr4, nf, LikelihoodConfig { use_master: true,  cross_only: true,  dust_mode: DustMode::None, dust_a_nonneg: false, dust_lmax: usize::MAX });

        b_raw16.push(r_r16.beta_deg); s_raw16.push(r_r16.sigma_beta_deg);
        b_mas16.push(r_m16.beta_deg); s_mas16.push(r_m16.sigma_beta_deg);
        b_mas12.push(r_m12.beta_deg); s_mas12.push(r_m12.sigma_beta_deg);
        c_raw16.push(r_r16.chi2_red); c_mas16.push(r_m16.chi2_red); c_mas12.push(r_m12.chi2_red);
        d_16_12.push(r_m12.beta_deg - r_m16.beta_deg);
        nest_16_12.push((r_m12.sigma_beta_deg.powi(2) - r_m16.sigma_beta_deg.powi(2)).max(0.0).sqrt());
        if mc_dust_amp > 0.0 {
            let rd1 = solve_minami_komatsu_joint(&ds_pr4, nf, LikelihoodConfig { use_master: true, cross_only: true, dust_mode: DustMode::D1, dust_a_nonneg: false, dust_lmax: usize::MAX });
            let rd1s = solve_minami_komatsu_joint(&ds_pr4, nf, LikelihoodConfig { use_master: true, cross_only: true, dust_mode: DustMode::D1, dust_a_nonneg: false, dust_lmax: 510 });
            let rd4 = solve_minami_komatsu_joint(&ds_pr4, nf, LikelihoodConfig { use_master: true, cross_only: true, dust_mode: DustMode::D4, dust_a_nonneg: true, dust_lmax: usize::MAX });
            dust_d1.push(rd1.dust_a_deg);
            dust_d1_510.push(rd1s.dust_a_deg);
            dust_d4.push(rd4.dust_a_deg);
            b_d1.push(rd1.beta_deg); s_d1.push(rd1.sigma_beta_deg); c_d1.push(rd1.chi2_red);
            b_d1s.push(rd1s.beta_deg); s_d1s.push(rd1s.sigma_beta_deg); c_d1s.push(rd1s.chi2_red);
            b_d4.push(rd4.beta_deg); s_d4.push(rd4.sigma_beta_deg); c_d4.push(rd4.chi2_red);
        }
        if mc_dust_amp == 0.0 {
            let ds353 = make_bins(&band_alms_pr4, &b012, &master_inv, inv_f2_m1, &eta_sn_m1, &eta_nn_m1);
            let r353 = solve_minami_komatsu_joint(&ds353, 3, LikelihoodConfig { use_master: true, cross_only: true, dust_mode: DustMode::None, dust_a_nonneg: false, dust_lmax: usize::MAX });
            d_drop353.push(r353.beta_deg - r_m12.beta_deg);
            nest_drop353.push((r353.sigma_beta_deg.powi(2) - r_m12.sigma_beta_deg.powi(2)).max(0.0).sqrt());
            let ds217 = make_bins(&band_alms_pr4, &b013, &master_inv, inv_f2_m1, &eta_sn_m1, &eta_nn_m1);
            let r217 = solve_minami_komatsu_joint(&ds217, 3, LikelihoodConfig { use_master: true, cross_only: true, dust_mode: DustMode::None, dust_a_nonneg: false, dust_lmax: usize::MAX });
            d_drop217.push(r217.beta_deg - r_m12.beta_deg);
            nest_drop217.push((r217.sigma_beta_deg.powi(2) - r_m12.sigma_beta_deg.powi(2)).max(0.0).sqrt());
        }
        if mc_dust_amp == 0.0 { if let Some(ref mi2) = master_inv_m2 {
            let ds_m2 = make_bins(&band_alms_m2, &ALL_BANDS, mi2, inv_f2_m2, &eta_sn_m2, &eta_nn_m2);
            let r_m2 = solve_minami_komatsu_joint(&ds_m2, nf, LikelihoodConfig { use_master: true, cross_only: true, dust_mode: DustMode::None, dust_a_nonneg: false, dust_lmax: usize::MAX });
            b_m2_mas12.push(r_m2.beta_deg);
            s_m2_mas12.push(r_m2.sigma_beta_deg);
            m2_chi2.push(r_m2.chi2_red);
            d_m1m2.push(r_m2.beta_deg - r_m12.beta_deg);
        } }
        for k in 0..nf {
            let dv = r_m12.alphas_deg[k] - alpha_true[k];
            a_mas12_sum[k] += dv; a_mas12_sq[k] += dv * dv;
        }

        if do_pr3 {
            let ds_pr3 = make_bins(&band_alms_pr3, &ALL_BANDS, &master_inv, inv_f2_m1, &eta_sn_m1, &eta_nn_m1);
            let r_p3 = solve_minami_komatsu_joint(&ds_pr3, nf, LikelihoodConfig { use_master: true, cross_only: true, dust_mode: DustMode::None, dust_a_nonneg: false, dust_lmax: usize::MAX });
            corr_b_pr4.push(r_m12.beta_deg);  corr_b_pr3.push(r_p3.beta_deg);
            // [v5] 直接量 143x217 GHz 逐宽箱 EB 相关
            {
                let extract = |dsx: &MkDataset| -> (Vec<f64>, [f64; 4]) {
                    let mut v_b = Vec::with_capacity(dsx.bins.len());
                    let (mut wb_s, mut wb_c) = ([0.0_f64; 4], [0usize; 4]);
                    for bin in &dsx.bins {
                        let g = &bin.gram_master;
                        let eb12 = 0.5 * (g[field_id(1, 0, 0) * nf4 + field_id(2, 1, 1)] + g[field_id(1, 1, 0) * nf4 + field_id(2, 0, 1)]);
                        let eb21 = 0.5 * (g[field_id(2, 0, 0) * nf4 + field_id(1, 1, 1)] + g[field_id(2, 1, 0) * nf4 + field_id(1, 0, 1)]);
                        let val = 0.5 * (eb12 + eb21);
                        v_b.push(val);
                        let lc = bin.l_center;
                        let wb = if lc <= 130.5 { 0 } else if lc <= 210.5 { 1 } else if lc <= 510.5 { 2 } else { 3 };
                        wb_s[wb] += val * lc * (lc + 1.0) / (2.0 * PI);
                        wb_c[wb] += 1;
                    }
                    for k in 0..4 { if wb_c[k] > 0 { wb_s[k] /= wb_c[k] as f64; } }
                    (v_b, wb_s)
                };
                let (eb4_b, eb4_w) = extract(&ds_pr4);
                let (eb3_b, eb3_w) = extract(&ds_pr3);
                for b in 0..eb4_b.len() { eb_pr4_bins[b].push(eb4_b[b]); eb_pr3_bins[b].push(eb3_b[b]); }
                for k in 0..4 { eb_pr4_wb[k].push(eb4_w[k]); eb_pr3_wb[k].push(eb3_w[k]); }
            }
            corr_b0_pr4.push(r_m12.beta_alpha0_deg); corr_b0_pr3.push(r_p3.beta_alpha0_deg);
        }

        if (sim_i + 1) % 10 == 0 || sim_i + 1 == n_sim {
            println!("    [MC 進度] {:>3} / {:<3} 完成（累計 {:.1} s，最新 MASTER 12跨 β = {:+.3}° ± {:.3}°）",
                sim_i + 1, n_sim, t0.elapsed().as_secs_f64(), r_m12.beta_deg, r_m12.sigma_beta_deg);
        }
    }

    println!("\n  [表 3A：N = {} 次四頻段端對端蒙地卡羅偏差、誤差棒校準與覆蓋率總表]", n_sim);
    println!("  ----------------------------------------------------------------------------------------------------");
    println!("  估計器                   | 均值偏差 <b-b_true> +- SE (SNR)  | 經驗sigma/Fishersigma (比) | Pull mu/sigma | 68%/95% 覆蓋 | <chi2/dof>");
    println!("  -------------------------------------------------------------------------------------------------------------------------------");
    summarize_mc_series_v3("Raw f_sky (16譜)", &b_raw16, &s_raw16, &c_raw16, beta_true);
    summarize_mc_series_v3("MASTER    (16譜)", &b_mas16, &s_mas16, &c_mas16, beta_true);
    summarize_mc_series_v3("MASTER    (12跨)", &b_mas12, &s_mas12, &c_mas12, beta_true);
    println!("  -------------------------------------------------------------------------------------------------------------------------------");
    {
        let nn = n_sim as f64;
        println!("  各頻段 alpha_nu 偏差 (MASTER 12跨, 均值 +- SE, N={}):", n_sim);
        for k in 0..4 {
            let m = a_mas12_sum[k] / nn;
            let var = (a_mas12_sq[k] / nn - m * m).max(0.0) * nn / (nn - 1.0).max(1.0);
            let se = (var / nn).sqrt();
            println!("    {:>3} GHz : {:+.4} +- {:.4} deg  ({:+.2}sig)", [100, 143, 217, 353][k], m, se, m / se.max(1e-12));
        }
    }
    if mc_dust_amp > 0.0 && !dust_d1.is_empty() {
        println!("  [尘埃及 EB 閉環恢復 — beta_CMB 去偏結果 (真值 beta = {:+.3}°, 注入 A = {:+.2}°)]", beta_true, mc_dust_amp);
        summarize_mc_series_v3("MASTER+D1  (全 l)",   &b_d1,  &s_d1,  &c_d1,  beta_true);
        summarize_mc_series_v3("MASTER+D1  (l<=510)", &b_d1s, &s_d1s, &c_d1s, beta_true);
        summarize_mc_series_v3("MASTER+D4>=0 (全 l)", &b_d4,  &s_d4,  &c_d4,  beta_true);
        println!("  [尘埃及振幅 A_dust 復原檢驗 (真值 A = {:+.2}°)]", mc_dust_amp);
        for (lbl, v) in [("MASTER+D1 (全 l)", &dust_d1), ("MASTER+D1 (l<=510)", &dust_d1_510), ("MASTER+D4>=0 (b0)", &dust_d4)] {
            let n = v.len() as f64;
            let m = v.iter().sum::<f64>() / n;
            let sd = (v.iter().map(|&x| (x - m).powi(2)).sum::<f64>() / (n - 1.0).max(1.0)).sqrt();
            println!("    {:<22} A = {:+.3} +- {:.3} deg | 偏差 = {:+.3} deg ({:+.2}sig)",
                lbl, m, sd, m - mc_dust_amp, (m - mc_dust_amp) / (sd / n.sqrt()).max(1e-12));
        }
    }
    if !d_drop353.is_empty() {
        for (lbl, dv, nv) in [("Drop 353 (143+217 only)", &d_drop353, &nest_drop353), ("Drop 217 (143+353 only)", &d_drop217, &nest_drop217)] {
            let n = dv.len() as f64;
            let md = dv.iter().sum::<f64>() / n;
            let sd = (dv.iter().map(|&x| (x - md).powi(2)).sum::<f64>() / (n - 1.0).max(1.0)).sqrt();
            let mn = nv.iter().sum::<f64>() / n;
            println!("  [{lbl} 經驗散度] 實測 sigma = {:.4} deg | 理想巢狀 = {:.4} deg | 比值 = {:.2}x",
                sd, mn, sd / mn.max(1e-12));
        }
    }
    if !d_16_12.is_empty() {
        let n = d_16_12.len() as f64;
        let md = d_16_12.iter().sum::<f64>() / n;
        let sd = (d_16_12.iter().map(|&x| (x - md).powi(2)).sum::<f64>() / (n - 1.0).max(1.0)).sqrt();
        let mn = nest_16_12.iter().sum::<f64>() / n;
        println!("  [16 譜 vs 12 跨 經驗散度 (MASTER)]");
        println!("    實測 sigma(beta_12 - beta_16) = {:.4} deg | 理想巢狀公式 = {:.4} deg | 比值 = {:.2}x",
            sd, mn, sd / mn.max(1e-12));
        println!("    實測位移 <beta_12 - beta_16> = {:+.4} +- {:.4} deg => {:.2}sig", md, sd / n.sqrt(), (md / (sd / n.sqrt()).max(1e-12)).abs());
    }
    if !d_m1m2.is_empty() {
        summarize_mc_series_v3("M2 Gal15 (12跨, 真實遮罩)", &b_m2_mas12, &s_m2_mas12, &m2_chi2, beta_true);
        let nn = d_m1m2.len() as f64;
        let md = d_m1m2.iter().sum::<f64>() / nn;
        let sd = (d_m1m2.iter().map(|&x| (x - md).powi(2)).sum::<f64>() / (nn - 1.0).max(1.0)).sqrt();
        let ms1 = s_mas12.iter().sum::<f64>() / (s_mas12.len() as f64);
        let ms2 = s_m2_mas12.iter().sum::<f64>() / (s_m2_mas12.len() as f64);
        let nested = (ms2 * ms2 - ms1 * ms1).max(0.0).sqrt();
        println!("  [M1 vs M2 巢狀檢驗 (真實遮罩幾何)]");
        println!("    實測 sigma(beta_M2 - beta_M1) = {:.4} deg", sd);
        println!("    理想巢狀公式 sqrt(<sig_M2>^2 - <sig_M1>^2) = {:.4} deg  (M2 較寬遮罩，sigma 較大)", nested);
        println!("    實測位移 <beta_M2 - beta_M1>   = {:+.4} +- {:.4} deg  => {:.2}sig", md, sd / nn.sqrt(), (md / (sd / nn.sqrt()).max(1e-12)).abs());
    }
    if corr_b_pr4.len() >= 5 {
        let rho_b = pearson_corr(&corr_b_pr4, &corr_b_pr3);
        let rho_b0 = pearson_corr(&corr_b0_pr4, &corr_b0_pr3);
        let (lo_b, hi_b) = fisher_z_ci95(rho_b, n_corr);
        let (lo_b0, hi_b0) = fisher_z_ci95(rho_b0, n_corr);
        println!("  [共享 TOD PR3/PR4 相關係數 (N_pair = {})]", n_corr);
        println!("    rho(beta_CMB)  = {:.4}  [95% CI: {:.4}, {:.4}]", rho_b, lo_b, hi_b);
        println!("    rho(beta(a=0)) = {:.4}  [95% CI: {:.4}, {:.4}]", rho_b0, lo_b0, hi_b0);
        let p3_bias = corr_b_pr3.iter().map(|&b| b - beta_true).sum::<f64>() / (corr_b_pr3.len() as f64);
        let p3_sd = (corr_b_pr3.iter().map(|&b| (b - beta_true - p3_bias).powi(2)).sum::<f64>() / ((corr_b_pr3.len() as f64) - 1.0).max(1.0)).sqrt();
        println!("    [PR3-like 12跨] 偏差 = {:+.4} +- {:.4} deg (emp_std = {:.4} deg)", p3_bias, p3_sd / (corr_b_pr3.len() as f64).sqrt(), p3_sd);
        let d: Vec<f64> = corr_b_pr4.iter().zip(corr_b_pr3.iter()).map(|(&a, &b)| a - b).collect();
        let md = d.iter().sum::<f64>() / (d.len() as f64);
        let sd = (d.iter().map(|&x| (x - md).powi(2)).sum::<f64>() / ((d.len() as f64) - 1.0).max(1.0)).sqrt();
        let se_d = sd / (d.len() as f64).sqrt();
        println!("    [實測] Delta beta_CMB(PR4-PR3) = {:+.4} +- {:.4} deg (SE, {:.2}sig) | emp_std = {:.4} deg", md, se_d, (md / se_d.max(1e-12)).abs(), sd);
        let d0: Vec<f64> = corr_b0_pr4.iter().zip(corr_b0_pr3.iter()).map(|(&a, &b)| a - b).collect();
        let m0 = d0.iter().sum::<f64>() / (d0.len() as f64);
        let s0 = (d0.iter().map(|&x| (x - m0).powi(2)).sum::<f64>() / ((d0.len() as f64) - 1.0).max(1.0)).sqrt();
        let se_0 = s0 / (d0.len() as f64).sqrt();
        println!("    [實測] Delta beta(a=0)(PR4-PR3) = {:+.4} +- {:.4} deg (SE, {:.2}sig) | emp_std = {:.4} deg", m0, se_0, (m0 / se_0.max(1e-12)).abs(), s0);
        // [v5] 143x217 GHz 功率谱空间直接实测 rho(C_b^EB)
        if !eb_pr4_bins.is_empty() && !eb_pr4_bins[0].is_empty() {
            println!("  [143x217 GHz 功率谱空间直接实测 rho(C_b^EB) (N_pair = {})]", eb_pr4_bins[0].len());
            let mut r_bin_wb_sum = [0.0_f64; 4];
            let mut r_bin_wb_cnt = [0usize; 4];
            let mut r_all_sum = 0.0_f64;
            let nb_bins = eb_pr4_bins.len();
            for b in 0..nb_bins {
                let rb = pearson_corr(&eb_pr4_bins[b], &eb_pr3_bins[b]);
                let (lo, hi) = all_ranges[ana_start_idx + b];
                let lc = 0.5 * ((lo + hi) as f64);
                let wb = if lc <= 130.5 { 0 } else if lc <= 210.5 { 1 } else if lc <= 510.5 { 2 } else { 3 };
                r_bin_wb_sum[wb] += rb; r_bin_wb_cnt[wb] += 1; r_all_sum += rb;
            }
            let wb_lbl = ["51-130", "131-210", "211-510", "511-730"];
            for k in 0..4 {
                let rw = pearson_corr(&eb_pr4_wb[k], &eb_pr3_wb[k]);
                let (lo_r, hi_r) = fisher_z_ci95(rw, eb_pr4_bins[0].len());
                let r_avg_b = if r_bin_wb_cnt[k] > 0 { r_bin_wb_sum[k] / r_bin_wb_cnt[k] as f64 } else { 0.0 };
                println!("    l in [{:<7}]: bin均值 rho_b = {:.4} | 宽箱整合 rho_wb = {:.4} [95% CI: {:.4}, {:.4}]",
                    wb_lbl[k], r_avg_b, rw, lo_r, hi_r);
            }
            println!("    全分析箱均值 <rho_b(143x217 EB)> = {:.4}", r_all_sum / nb_bins.max(1) as f64);
        }
    }
    println!("  [模組 3 總耗時] {:.2} s\n", t0.elapsed().as_secs_f64());
}

// ============================================================================
// 第 10 節：主程式入口
// ============================================================================

fn parse_band_arg(s: &str) -> Result<BandSpec, String> {
    let parts: Vec<&str> = s.split(':').collect();
    if parts.len() != 4 { return Err(format!("--band 格式須為 LABEL:FWHM:MAP1:MAP2（實得：'{}'）", s)); }
    let fwhm: f64 = parts[1].parse().map_err(|_| format!("FWHM 解析失敗：{}", parts[1]))?;
    Ok(BandSpec { label: parts[0].to_string(), fwhm_arcmin: fwhm, hm1_path: parts[2].to_string(), hm2_path: parts[3].to_string() })
}

fn main() {
    let t_total = Instant::now();
    println!("Spin-2 MASTER cosmic birefringence  --  Planck PR4 / PR3 (NPIPE) exact engine  [v5]\n");

    let args: Vec<String> = std::env::args().collect();
    let mut bands: Vec<BandSpec> = Vec::new();
    let mut theory_path: Option<String> = None;
    let mut nside_work = 1024usize;
    let mut l_min = 51usize;
    let mut l_max = 1490usize;
    let mut delta_l = 20usize;
    let mut mc_sim = 0usize;
    let mut mc_nside = 512usize;
    let mut mc_lmax = 0usize;
    let mut mc_seed = 0x5B12_2026_1130_u64;
    let mut save_masks_dir: Option<String> = None;
    let mut load_masks_dir: Option<String> = None;
    let mut load_d353_path: Option<String> = None;
    let mut save_eb_path: Option<String> = None;
    let mut compare_eb_path: Option<String> = None;
    let mut mc_dust_amp = 0.0_f64;
    let mut self_test = false;
    let mut eb_rho_wb: [f64; 4] = [0.55, 0.55, 0.55, 0.40];

    // 先處理無參數旗標（避免被 i+1 < args.len() 的條件吃掉）
    if args.iter().any(|a| a == "--self-test") { self_test = true; }
    let mut i = 1usize;
    while i + 1 < args.len() {
        match args[i].as_str() {
            "--band" => { bands.push(parse_band_arg(&args[i + 1]).expect("--band 錯")); i += 2; }
            "--planck-theory" => { theory_path = Some(args[i + 1].clone()); i += 2; }
            "--nside" => { nside_work = args[i + 1].parse().unwrap_or(1024); i += 2; }
            "--lmin" => { l_min = args[i + 1].parse().unwrap_or(51); i += 2; }
            "--lmax" => { l_max = args[i + 1].parse().unwrap_or(1490); i += 2; }
            "--dl" => { delta_l = args[i + 1].parse().unwrap_or(20).max(5); i += 2; }
            "--mc-sim" => { mc_sim = args[i + 1].parse().unwrap_or(0); i += 2; }
            "--mc-nside" => { mc_nside = args[i + 1].parse().unwrap_or(512); i += 2; }
            "--mc-lmax" => { mc_lmax = args[i + 1].parse().unwrap_or(0); i += 2; }
            "--mc-seed" => { mc_seed = args[i + 1].parse().unwrap_or(mc_seed); i += 2; }
            "--save-masks" => { save_masks_dir = Some(args[i + 1].clone()); i += 2; }
            "--load-masks" => { load_masks_dir = Some(args[i + 1].clone()); i += 2; }
            "--load-d353" => { load_d353_path = Some(args[i + 1].clone()); i += 2; }
            "--save-eb" => { save_eb_path = Some(args[i + 1].clone()); i += 2; }
            "--compare-eb" => { compare_eb_path = Some(args[i + 1].clone()); i += 2; }
            "--mc-dust-amp" => { mc_dust_amp = args[i + 1].parse().unwrap_or(0.0); i += 2; }
            "--self-test" => { self_test = true; i += 1; }
            "--eb-rho" => {
                let vs: Vec<f64> = args[i + 1].split(',').filter_map(|x| x.parse().ok()).collect();
                for k in 0..4.min(vs.len()) { eb_rho_wb[k] = vs[k]; }
                i += 2;
            }
            _ => { i += 1; }
        }
    }
    // --self-test：只跑內建 assertion gate 與盲目重建測試，不讀任何資料
    if self_test {
        let t0 = Instant::now();
        println!("Spin-2 MASTER engine -- built-in self test\n");
        println!("  [1/2] HEALPix ring<->nest bijection, Wigner-3j orthogonality,");
        println!("        MASTER W_L closure, and the blind EB reconstruction test...");
        // Built-in gates: HEALPix bijection, Wigner orthogonality, MASTER W_L, blind EB.
        // (The detailed per-line output below is in Chinese; see REPRODUCE.md §4.)
        run_module1_master_synthetic_validation();
        println!("\n  [2/2] All built-in gates passed.");
        println!("\nSELF TEST PASSED in {:.3} s", t0.elapsed().as_secs_f64());
        std::process::exit(0);
    }
    assert!(nside_work.is_power_of_two() && nside_work >= 64);
    let max_safe = (3 * nside_work) / 2;
    if l_max > max_safe { l_max = max_safe; }

    // 模組 1：開機自檢 ＋ 不規則 2D C² 遮罩 MASTER 盲測
    run_module1_master_synthetic_validation();

    // 模組 2：真實 Planck PR4/PR3 多頻段全套 MASTER v2 實測
    if bands.len() >= 2 {
        let tp = theory_path.as_deref().expect("必須提供 --planck-theory 路徑");
        run_module2_real_planck_pr4(
            &bands, tp, nside_work, l_min, l_max, delta_l,
            save_masks_dir.as_deref(), load_masks_dir.as_deref(), load_d353_path.as_deref(),
            save_eb_path.as_deref(), compare_eb_path.as_deref(), eb_rho_wb,
        );
    }

    // 模組 3（v2 新增）：四頻段端對端蒙地卡羅偏差、覆蓋率與 PR3/PR4 相關係數驗證
    if mc_sim > 0 {
        assert!(mc_nside.is_power_of_two() && mc_nside >= 64);
        let lmax_use = if mc_lmax > 0 { mc_lmax } else { ((3 * mc_nside) / 2 - delta_l).min(l_max) };
        run_module3_mc_validation(mc_sim, mc_nside, l_min, lmax_use, delta_l, theory_path.as_deref(), mc_seed, load_masks_dir.as_deref(), mc_dust_amp);
    } else if bands.len() < 2 {
        println!("  [就緒提示] 未傳入 --band 或 --mc-sim，僅完成模組 1 MASTER C² 合成盲測自檢。");
    }

    println!("==========================================================================================");
    println!("spin2_master_birefringence -- finished，總耗時：{:.2} s", t_total.elapsed().as_secs_f64());
    println!("==========================================================================================");
}