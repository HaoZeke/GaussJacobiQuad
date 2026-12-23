// BEGIN_HEADER
// -----------------------------------------------------------------------------
// Gauss-Jacobi Quadrature Implementation
// Authors: Rohit Goswami <rgoswami[at]ieee.org>
// Source: GaussJacobiQuad Library
// License: MIT
// GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
// -----------------------------------------------------------------------------
// END_HEADER
//! Gauss-Jacobi quadrature: safe bindings to the **GaussJacobiQuad** Fortran
//! library, and rules in Rust.
//!
//! - Feature `native` (default) calls the library through its C ABI,
//!   `libgjp_cinterp`. The functions of this module, such as `gauss_jacobi`,
//!   marshal arrays and status codes and offer every [`Method`] of the library.
//!   Build `libgjp_cinterp` with meson first, then point `GJP_CINTERP` at the
//!   `.so` (or install a `gjp_cinterp.pc`).
//! - Feature `spectral` needs no other library. Its module `rules` has Gauss,
//!   Radau and Lobatto rules and barycentric interpolation, and the functions
//!   next to it are for Clenshaw-Curtis panels and exponential integrals.
//!
//! # Example
//!
//! ```no_run
//! # #[cfg(feature = "native")]
//! # {
//! use gauss_jacobi_quad::{gauss_jacobi, Method};
//!
//! let (x, w) = gauss_jacobi(32, 0.0, 0.0, Method::Auto).unwrap();
//! assert_eq!(x.len(), 32);
//! assert!(w.iter().all(|&wi| wi > 0.0));
//! # }
//! ```

#[cfg(feature = "native")]
use std::ffi::{CStr, CString};
#[cfg(feature = "native")]
use std::os::raw::{c_char, c_double, c_int};
#[cfg(feature = "native")]
use std::ptr;

#[cfg(feature = "dlpack")]
pub use dlpk;

mod rule;
pub use rule::{Ends, JacobiRule, RuleError};

#[cfg(feature = "spectral")]
mod dd;
#[cfg(feature = "spectral")]
mod gst;
#[cfg(feature = "spectral")]
mod jacobi;
#[cfg(feature = "spectral")]
pub mod rules;
#[cfg(feature = "spectral")]
mod spectral;
#[cfg(feature = "spectral")]
pub use spectral::{
    cc_project, cc_synthesize, chebyshev_antiderivative, clenshaw, clenshaw_bound,
    clenshaw_curtis_panel, direct_cosine_synthesize, direct_project, direct_sine_synthesize,
    dst_project, dst_synthesize, endpoint_trapezoid_array, forward_inplace,
    gauss_legendre_two_point, half_period_grid, log_composite_trapezoid,
    log_composite_trapezoid_by, log_stable_trapezoid, midpoint_integral,
    midpoint_trapezoid_enclosure, monotone_exponential_enclosure, piecewise_exponential_integral,
    piecewise_exponential_integral_by, piecewise_exponential_panel, ChirpGrid, ChirpMap,
    ClenshawCurtisPanel, EvaluationError, ExponentialSample, HalfPeriodGrid, MapPoint,
    MonotoneExponentialEnclosure, SpectralError,
};

/// Status codes matching `GaussJacobiQuadCInterp.h`.
#[repr(i32)]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Status {
    Ok = 0,
    ErrNpts = 1,
    ErrAlpha = 2,
    ErrBeta = 3,
    ErrMethod = 4,
    ErrBogaertAb = 5,
    /// Not used: `bogaert` takes every `npts`.
    ErrBogaertN = 6,
    ErrBounds = 7,
    Unknown = -1,
}

#[cfg(feature = "native")]
impl From<c_int> for Status {
    fn from(v: c_int) -> Self {
        match v {
            0 => Status::Ok,
            1 => Status::ErrNpts,
            2 => Status::ErrAlpha,
            3 => Status::ErrBeta,
            4 => Status::ErrMethod,
            5 => Status::ErrBogaertAb,
            6 => Status::ErrBogaertN,
            7 => Status::ErrBounds,
            _ => Status::Unknown,
        }
    }
}

impl Status {
    pub fn message(self) -> &'static str {
        match self {
            Status::Ok => "ok",
            Status::ErrNpts => "npts must be positive",
            Status::ErrAlpha => "alpha must be greater than -1",
            Status::ErrBeta => "beta must be greater than -1",
            Status::ErrMethod => {
                "unknown method (use auto|rec|gw|algo665|algo665_dc|sturm|glr|gst|bogaert)"
            }
            Status::ErrBogaertAb => "bogaert requires alpha=beta=0 (Gauss-Legendre only)",
            Status::ErrBogaertN => "not used: bogaert takes every npts",
            Status::ErrBounds => "invalid interval or non-finite scaled node or weight",
            Status::Unknown => "unknown status",
        }
    }
}

/// Error from the C library or argument validation.
#[derive(Debug, thiserror::Error)]
pub enum Error {
    #[error("gauss_jacobi_rule_c: {status:?} ({msg}) method={method:?}")]
    Library {
        status: Status,
        msg: &'static str,
        method: Option<String>,
    },
    /// `gauss_lobatto_rule_c` returned a non-zero status, or `npts` was rejected.
    #[error("gauss_lobatto_rule_c: {status:?} ({msg}) method={method:?}")]
    Lobatto {
        status: Status,
        msg: &'static str,
        method: Option<String>,
    },
    /// `gauss_jacobi_scale_c` returned a non-zero status.
    #[error("gauss_jacobi_scale_c: {status:?} ({msg})")]
    Scale { status: Status, msg: &'static str },
    /// `nodes` and `weights` differ in length.
    #[error("gauss_jacobi_scale: nodes and weights must have the same length")]
    ScaleLength,
    /// Empty input, or a length that does not fit in `i32`.
    #[error("gauss_jacobi_scale: npts must be positive and fit in a C int")]
    ScaleNpts,
    #[cfg(feature = "dlpack")]
    #[error("dlpack error: {0}")]
    DlPack(String),
    #[error("invalid method string (interior NUL)")]
    Nul(#[from] std::ffi::NulError),
}

/// Method selection for `gauss_jacobi`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Method {
    /// `select_method_auto` policy (empty / `"auto"`).
    #[default]
    Auto,
    Rec,
    Gw,
    Algo665,
    Algo665Dc,
    Sturm,
    Glr,
    /// Fourth-order globally convergent iteration; every value is rounded once.
    Gst,
    Bogaert,
}

impl Method {
    pub fn as_c_str(self) -> Option<&'static str> {
        match self {
            Method::Auto => None,
            Method::Rec => Some("rec"),
            Method::Gw => Some("gw"),
            Method::Algo665 => Some("algo665"),
            Method::Algo665Dc => Some("algo665_dc"),
            Method::Sturm => Some("sturm"),
            Method::Glr => Some("glr"),
            Method::Gst => Some("gst"),
            Method::Bogaert => Some("bogaert"),
        }
    }
}

#[cfg(feature = "native")]
#[link(name = "gjp_cinterp")]
extern "C" {
    fn gauss_jacobi_rule_c(
        npts: c_int,
        alpha: c_double,
        beta: c_double,
        x: *mut c_double,
        wts: *mut c_double,
        method: *const c_char,
    ) -> c_int;

    fn gauss_lobatto_rule_c(
        npts: c_int,
        x: *mut c_double,
        wts: *mut c_double,
        method: *const c_char,
    ) -> c_int;

    fn gauss_jacobi_ends_c(
        npts: c_int,
        alpha: c_double,
        beta: c_double,
        ends: c_int,
        x: *mut c_double,
        wts: *mut c_double,
        one_minus_x: *mut c_double,
        one_plus_x: *mut c_double,
        log_wts: *mut c_double,
        bary_wts: *mut c_double,
    ) -> c_int;

    fn gauss_jacobi_scale_c(
        npts: c_int,
        alpha: c_double,
        beta: c_double,
        a: c_double,
        b: c_double,
        x: *mut c_double,
        wts: *mut c_double,
    ) -> c_int;

    fn gjp_status_string(status: c_int) -> *const c_char;
}

/// Human-readable status from the C library (static C string).
#[cfg(feature = "native")]
pub fn status_string(status: Status) -> String {
    unsafe {
        let p = gjp_status_string(status as c_int);
        if p.is_null() {
            return status.message().to_string();
        }
        CStr::from_ptr(p).to_string_lossy().into_owned()
    }
}

/// Compute Gauss-Jacobi nodes and weights.
///
/// Returns `(nodes, weights)` of length `npts`, ordered as produced by the
/// library (typically ascending nodes).
#[cfg(feature = "native")]
pub fn gauss_jacobi(
    npts: usize,
    alpha: f64,
    beta: f64,
    method: Method,
) -> Result<(Vec<f64>, Vec<f64>), Error> {
    if npts == 0 || npts > i32::MAX as usize {
        return Err(Error::Library {
            status: Status::ErrNpts,
            msg: Status::ErrNpts.message(),
            method: method.as_c_str().map(str::to_string),
        });
    }
    let mut x = vec![0.0_f64; npts];
    let mut w = vec![0.0_f64; npts];
    let c_method: Option<CString> = match method.as_c_str() {
        None => None,
        Some(s) => Some(CString::new(s)?),
    };
    let method_ptr = match c_method.as_ref() {
        Some(value) => value.as_ptr(),
        None => ptr::null(),
    };

    let st = unsafe {
        gauss_jacobi_rule_c(
            npts as c_int,
            alpha,
            beta,
            x.as_mut_ptr(),
            w.as_mut_ptr(),
            method_ptr,
        )
    };
    let status = Status::from(st);
    if status != Status::Ok {
        return Err(Error::Library {
            status,
            msg: status.message(),
            method: method.as_c_str().map(str::to_string),
        });
    }
    Ok((x, w))
}

/// Compute Gauss-Lobatto-Legendre nodes and weights on `[-1, 1]`.
///
/// `npts` must be at least 2. The rule is exact for polynomials of degree
/// `<= 2*npts - 3`. Endpoints are `-1` and `1`. Interior nodes are the
/// Gauss-Jacobi rule with `alpha = beta = 1`, so [`Method::Auto`] is the
/// same O(n) policy as [`gauss_jacobi`].
#[cfg(feature = "native")]
pub fn gauss_lobatto(npts: usize, method: Method) -> Result<(Vec<f64>, Vec<f64>), Error> {
    if npts < 2 || npts > i32::MAX as usize {
        return Err(Error::Lobatto {
            status: Status::ErrNpts,
            msg: "npts must be at least 2 and fit in a C int",
            method: method.as_c_str().map(str::to_string),
        });
    }
    let mut x = vec![0.0_f64; npts];
    let mut w = vec![0.0_f64; npts];
    let c_method: Option<CString> = match method.as_c_str() {
        None => None,
        Some(s) => Some(CString::new(s)?),
    };
    let method_ptr = match c_method.as_ref() {
        Some(value) => value.as_ptr(),
        None => ptr::null(),
    };
    let st =
        unsafe { gauss_lobatto_rule_c(npts as c_int, x.as_mut_ptr(), w.as_mut_ptr(), method_ptr) };
    let status = Status::from(st);
    if status != Status::Ok {
        return Err(Error::Lobatto {
            status,
            msg: status.message(),
            method: method.as_c_str().map(str::to_string),
        });
    }
    Ok((x, w))
}

/// Rule for the weight `(1-x)^alpha (1+x)^beta` with the chosen ends as nodes,
/// by `gauss_jacobi_ends_c`.
///
/// `npts` counts the fixed nodes. The rule is exact for polynomials of degree
/// `2 npts - 1`, less one for every fixed node. With the feature `spectral`,
/// `rules::gauss_jacobi_ends` computes the same rule without the library.
#[cfg(feature = "native")]
pub fn gauss_jacobi_ends(
    npts: usize,
    alpha: f64,
    beta: f64,
    ends: Ends,
) -> Result<JacobiRule, RuleError> {
    native_ends(npts, alpha, beta, ends, true)
}

/// [`gauss_jacobi_ends`] for weights that may leave the range of `f64`:
/// [`JacobiRule::weights`] is empty and [`JacobiRule::log_weights`] has them.
#[cfg(feature = "native")]
pub fn gauss_jacobi_ends_log(
    npts: usize,
    alpha: f64,
    beta: f64,
    ends: Ends,
) -> Result<JacobiRule, RuleError> {
    native_ends(npts, alpha, beta, ends, false)
}

#[cfg(feature = "native")]
fn native_ends(
    npts: usize,
    alpha: f64,
    beta: f64,
    ends: Ends,
    with_weights: bool,
) -> Result<JacobiRule, RuleError> {
    let minimum = ends.minimum();
    let n = match c_int::try_from(npts) {
        Ok(n) if npts >= minimum => n,
        _ => return Err(RuleError::Npts { npts, minimum }),
    };
    let mut rule = JacobiRule {
        nodes: vec![0.0; npts],
        weights: vec![0.0; if with_weights { npts } else { 0 }],
        one_minus_x: vec![0.0; npts],
        one_plus_x: vec![0.0; npts],
        log_weights: vec![0.0; npts],
        barycentric_weights: vec![0.0; npts],
    };
    let weights = if with_weights {
        rule.weights.as_mut_ptr()
    } else {
        ptr::null_mut()
    };
    // SAFETY: every pointer is null or has room for `npts` values.
    let status = unsafe {
        gauss_jacobi_ends_c(
            n,
            alpha,
            beta,
            ends as c_int,
            rule.nodes.as_mut_ptr(),
            weights,
            rule.one_minus_x.as_mut_ptr(),
            rule.one_plus_x.as_mut_ptr(),
            rule.log_weights.as_mut_ptr(),
            rule.barycentric_weights.as_mut_ptr(),
        )
    };
    match Status::from(status) {
        Status::Ok => Ok(rule),
        Status::ErrNpts => Err(RuleError::Npts { npts, minimum }),
        Status::ErrAlpha => Err(RuleError::Alpha { alpha }),
        Status::ErrBeta => Err(RuleError::Beta { beta }),
        _ => Err(RuleError::Bounds { alpha, beta }),
    }
}

/// Force a method by raw C string (e.g. `"sturm_caf"` is rejected by C surface;
/// use Fortran for CAF). Empty / `"auto"` select the policy.
#[cfg(feature = "native")]
pub fn gauss_jacobi_method_str(
    npts: usize,
    alpha: f64,
    beta: f64,
    method: &str,
) -> Result<(Vec<f64>, Vec<f64>), Error> {
    if npts == 0 || npts > i32::MAX as usize {
        return Err(Error::Library {
            status: Status::ErrNpts,
            msg: Status::ErrNpts.message(),
            method: Some(method.to_string()),
        });
    }
    let mut x = vec![0.0_f64; npts];
    let mut w = vec![0.0_f64; npts];
    let c_method = if method.is_empty() || method == "auto" {
        None
    } else {
        Some(CString::new(method)?)
    };
    let method_ptr = match c_method.as_ref() {
        Some(value) => value.as_ptr(),
        None => ptr::null(),
    };
    let st = unsafe {
        gauss_jacobi_rule_c(
            npts as c_int,
            alpha,
            beta,
            x.as_mut_ptr(),
            w.as_mut_ptr(),
            method_ptr,
        )
    };
    let status = Status::from(st);
    if status != Status::Ok {
        return Err(Error::Library {
            status,
            msg: status.message(),
            method: Some(method.to_string()),
        });
    }
    Ok((x, w))
}

/// Map nodes and weights from `[-1, 1]` onto `[a, b]`.
///
/// Nodes are one ties-to-even binary64 rounding of the real expression
/// `(b - a) / 2 * x + (a + b) / 2`. Weights are one ties-to-even binary64
/// rounding of `w * H**(alpha + beta + 1)`, where `H` is the binary64
/// half-width `fl((b - a) / 2)`. A half-width that flushes to zero is
/// treated as `2**-1075`. `x = -1` is exactly `a` and
/// `x = 1` is exactly `b`. A non-finite scaled node or weight is an error.
/// A weight factor that overflows on its own is not an error when the
/// product with the weight is finite.
///
/// `nodes` and `weights` must have the same length, and that length must fit
/// in `i32`. The C call is not made when the length is rejected.
#[cfg(feature = "native")]
pub fn gauss_jacobi_scale(
    nodes: &[f64],
    weights: &[f64],
    alpha: f64,
    beta: f64,
    a: f64,
    b: f64,
) -> Result<(Vec<f64>, Vec<f64>), Error> {
    if nodes.len() != weights.len() {
        return Err(Error::ScaleLength);
    }
    if nodes.is_empty() || nodes.len() > i32::MAX as usize {
        return Err(Error::ScaleNpts);
    }
    let mut x = nodes.to_vec();
    let mut w = weights.to_vec();
    let st = unsafe {
        gauss_jacobi_scale_c(
            nodes.len() as c_int,
            alpha,
            beta,
            a,
            b,
            x.as_mut_ptr(),
            w.as_mut_ptr(),
        )
    };
    let status = Status::from(st);
    if status != Status::Ok {
        return Err(Error::Scale {
            status,
            msg: status.message(),
        });
    }
    Ok((x, w))
}

/// Convert an owned `Vec<f64>` into a zero-copy 1-D CPU DLPack v1.0 tensor
/// (`dlpk::DLPackTensor`).
///
/// Works with or without the `native` feature (for example alongside
/// `spectral` panels) so quadrature arrays cross into Python, PyTorch, JAX,
/// CuPy, or C/C++ consumers without copying.
#[cfg(feature = "dlpack")]
pub fn vec_to_dlpack(values: Vec<f64>) -> Result<dlpk::DLPackTensor, Error> {
    dlpk::DLPackTensor::try_from(values).map_err(|e| Error::DlPack(e.to_string()))
}

/// Byte length of `n` host `f64` values after the slice-safety checks.
///
/// Called before `from_raw_parts` / `from_raw_parts_mut`. Rust requires
/// `n * size_of::<f64>() <= isize::MAX`. The C ABI takes the count as
/// `c_int`, so `n` must also fit in `i32`. A zero length is rejected here
/// so callers never build a slice from an empty tensor.
#[cfg(all(feature = "native", feature = "dlpack"))]
fn dlpack_f64_nbytes(n: usize) -> Result<usize, Error> {
    if n == 0 {
        return Err(Error::DlPack(
            "zero-length DLPack tensor rejected".to_string(),
        ));
    }
    if n > i32::MAX as usize {
        return Err(Error::DlPack(format!("DLPack length {n} exceeds i32::MAX")));
    }
    let nbytes = n
        .checked_mul(std::mem::size_of::<f64>())
        .ok_or_else(|| Error::DlPack("DLPack byte length overflows".to_string()))?;
    if nbytes > isize::MAX as usize {
        return Err(Error::DlPack(format!(
            "DLPack byte length {nbytes} exceeds isize::MAX"
        )));
    }
    Ok(nbytes)
}

#[cfg(all(feature = "native", feature = "dlpack"))]
fn dlpack_host_f64_slice(tensor: &dlpk::DLPackTensor) -> Result<&[f64], Error> {
    use dlpk::sys::{DLDataTypeCode, DLDeviceType};

    let dev = tensor.device();
    let host_ok = matches!(
        dev.device_type,
        DLDeviceType::kDLCPU
            | DLDeviceType::kDLCUDAHost
            | DLDeviceType::kDLROCMHost
            | DLDeviceType::kDLCUDAManaged
    );
    if !host_ok {
        return Err(Error::DlPack(format!(
            "requires host-accessible CPU/pinned DLPack tensor; got device {:?} (silent GPU-to-CPU transfer disabled)",
            dev
        )));
    }
    let shape = tensor.shape();
    if shape.len() != 1 {
        return Err(Error::DlPack(format!(
            "expected 1-D DLPack tensor, got ndim={}",
            shape.len()
        )));
    }
    let dt = tensor.dtype();
    if dt.code != DLDataTypeCode::kDLFloat || dt.bits != 64 || dt.lanes != 1 {
        return Err(Error::DlPack(format!(
            "expected float64 DLPack tensor, got code={:?} bits={} lanes={}",
            dt.code, dt.bits, dt.lanes
        )));
    }
    let n = usize::try_from(shape[0]).map_err(|_| {
        Error::DlPack(format!(
            "expected non-negative 1-D DLPack length, got {}",
            shape[0]
        ))
    })?;
    if let Some(strides) = tensor.strides() {
        if n > 1 && strides[0] != 1 {
            return Err(Error::DlPack(format!(
                "expected contiguous 1-D DLPack tensor (stride 1), got stride {}",
                strides[0]
            )));
        }
    }
    // Length bounds before `data_ptr` / `from_raw_parts` (no slice on failure).
    let nbytes = dlpack_f64_nbytes(n)?;
    // dlpk::DLPackTensor::data_ptr already applies `byte_offset`.
    let ptr = tensor
        .data_ptr::<f64>()
        .map_err(|e| Error::DlPack(e.to_string()))?;
    if ptr.is_null() {
        return Err(Error::DlPack(
            "DLPack tensor has null data pointer".to_string(),
        ));
    }
    if !ptr.is_aligned() {
        return Err(Error::DlPack(
            "DLPack data pointer must be 8-byte aligned".to_string(),
        ));
    }
    let addr = ptr as usize;
    if addr.checked_add(nbytes).is_none() {
        return Err(Error::DlPack("DLPack byte range overflows".to_string()));
    }
    // SAFETY: host-accessible, 1-D contiguous, 8-byte aligned float64.
    // `dlpack_f64_nbytes` guaranteed `n <= i32::MAX` and
    // `n * size_of::<f64>() <= isize::MAX`, and `n > 0`.
    Ok(unsafe { std::slice::from_raw_parts(ptr, n) })
}

/// Validated mutable host `f64` pointer and length for `tensor`.
///
/// Returns the pointer instead of a `&mut [f64]`. `gauss_jacobi_into_dlpack`
/// must reject overlapping `x_dst` and `w_dst` before
/// `from_raw_parts_mut`: two live mutable slices of the same bytes would be
/// undefined behavior. The length checks in [`dlpack_f64_nbytes`] run before
/// this function returns, so every `from_raw_parts_mut` caller has already
/// enforced `n <= i32::MAX` and `nbytes <= isize::MAX`.
///
/// `dlpk` 0.4.1 exposes `DLPackTensor::flags` and `DLPackTensor::is_copied`.
/// `is_copied()` is true when `DLPACK_FLAG_BITMASK_IS_COPIED` is set. The
/// dlpk 0.4.1 header says that bit means the consumer solely owns the buffer
/// until the deleter runs. `TryFrom<Vec<T>>` (used by [`vec_to_dlpack`]) sets
/// it, so an owned copy is a valid destination and is not rejected.
/// `is_read_only()` is the write prohibition.
#[cfg(all(feature = "native", feature = "dlpack"))]
fn dlpack_host_f64_slice_mut(tensor: &mut dlpk::DLPackTensor) -> Result<(*mut f64, usize), Error> {
    use dlpk::sys::{DLDataTypeCode, DLDeviceType};

    if tensor.is_read_only() {
        return Err(Error::DlPack(
            "destination DLPack tensor is marked READ_ONLY".to_string(),
        ));
    }
    let dev = tensor.device();
    let host_ok = matches!(
        dev.device_type,
        DLDeviceType::kDLCPU
            | DLDeviceType::kDLCUDAHost
            | DLDeviceType::kDLROCMHost
            | DLDeviceType::kDLCUDAManaged
    );
    if !host_ok {
        return Err(Error::DlPack(format!(
            "requires host-accessible CPU/pinned DLPack tensor; got device {:?} (silent GPU-to-CPU transfer disabled)",
            dev
        )));
    }
    let shape = tensor.shape();
    if shape.len() != 1 {
        return Err(Error::DlPack(format!(
            "expected 1-D DLPack tensor, got ndim={}",
            shape.len()
        )));
    }
    let dt = tensor.dtype();
    if dt.code != DLDataTypeCode::kDLFloat || dt.bits != 64 || dt.lanes != 1 {
        return Err(Error::DlPack(format!(
            "expected float64 DLPack tensor, got code={:?} bits={} lanes={}",
            dt.code, dt.bits, dt.lanes
        )));
    }
    let n = usize::try_from(shape[0]).map_err(|_| {
        Error::DlPack(format!(
            "expected non-negative 1-D DLPack length, got {}",
            shape[0]
        ))
    })?;
    if let Some(strides) = tensor.strides() {
        if n > 1 && strides[0] != 1 {
            return Err(Error::DlPack(format!(
                "expected contiguous 1-D DLPack tensor (stride 1), got stride {}",
                strides[0]
            )));
        }
    }
    // Length bounds before `data_ptr_mut` / `from_raw_parts_mut`.
    let nbytes = dlpack_f64_nbytes(n)?;
    // dlpk::DLPackTensor::data_ptr_mut already applies `byte_offset`.
    // It panics if READ_ONLY is set; that flag was rejected above.
    let ptr = tensor
        .data_ptr_mut::<f64>()
        .map_err(|e| Error::DlPack(e.to_string()))?;
    if ptr.is_null() {
        return Err(Error::DlPack(
            "DLPack tensor has null data pointer".to_string(),
        ));
    }
    if !ptr.is_aligned() {
        return Err(Error::DlPack(
            "DLPack data pointer must be 8-byte aligned".to_string(),
        ));
    }
    let addr = ptr as usize;
    if addr.checked_add(nbytes).is_none() {
        return Err(Error::DlPack("DLPack byte range overflows".to_string()));
    }
    Ok((ptr, n))
}

/// Compute Gauss-Jacobi nodes and weights and return zero-copy owned
/// DLPack v1.0 CPU tensors (`dlpk::DLPackTensor`).
#[cfg(all(feature = "native", feature = "dlpack"))]
pub fn gauss_jacobi_dlpack(
    npts: usize,
    alpha: f64,
    beta: f64,
    method: Method,
) -> Result<(dlpk::DLPackTensor, dlpk::DLPackTensor), Error> {
    let (x, w) = gauss_jacobi(npts, alpha, beta, method)?;
    Ok((vec_to_dlpack(x)?, vec_to_dlpack(w)?))
}

/// Compute Gauss-Lobatto-Legendre nodes and weights and return zero-copy owned
/// DLPack v1.0 CPU tensors (`dlpk::DLPackTensor`).
#[cfg(all(feature = "native", feature = "dlpack"))]
pub fn gauss_lobatto_dlpack(
    npts: usize,
    method: Method,
) -> Result<(dlpk::DLPackTensor, dlpk::DLPackTensor), Error> {
    let (x, w) = gauss_lobatto(npts, method)?;
    Ok((vec_to_dlpack(x)?, vec_to_dlpack(w)?))
}

/// Compute Gauss-Jacobi nodes and weights directly into caller-owned writable
/// host-accessible (`kDLCPU`, `kDLCUDAHost`, `kDLROCMHost`, `kDLCUDAManaged`)
/// DLPack v1.0 tensors with zero internal allocations.
///
/// `dlpk` 0.4.1 `is_copied()` means sole consumer ownership, which
/// [`vec_to_dlpack`] sets. Those tensors are accepted. Read-only tensors,
/// overlapping `x_dst` and `w_dst`, a length outside `1..=i32::MAX`, and a
/// byte size above `isize::MAX` are rejected.
#[cfg(all(feature = "native", feature = "dlpack"))]
pub fn gauss_jacobi_into_dlpack(
    npts: usize,
    alpha: f64,
    beta: f64,
    method: Method,
    x_dst: &mut dlpk::DLPackTensor,
    w_dst: &mut dlpk::DLPackTensor,
) -> Result<(), Error> {
    if npts == 0 || npts > i32::MAX as usize {
        return Err(Error::Library {
            status: Status::ErrNpts,
            msg: Status::ErrNpts.message(),
            method: method.as_c_str().map(str::to_string),
        });
    }
    let (x_ptr, x_len) = dlpack_host_f64_slice_mut(x_dst)?;
    let (w_ptr, w_len) = dlpack_host_f64_slice_mut(w_dst)?;
    if x_len != npts || w_len != npts {
        return Err(Error::DlPack(format!(
            "destination lengths ({}, {}) must match npts={}",
            x_len, w_len, npts
        )));
    }
    let nbytes = dlpack_f64_nbytes(npts)?;
    let x_start = x_ptr as usize;
    let w_start = w_ptr as usize;
    if x_start < w_start + nbytes && w_start < x_start + nbytes {
        return Err(Error::DlPack(
            "x_dst and w_dst DLPack buffers must not overlap".to_string(),
        ));
    }
    // SAFETY: `dlpack_host_f64_slice_mut` checked host device, rank 1, f64,
    // unit stride, alignment, non-null, `n <= i32::MAX`, and
    // `nbytes <= isize::MAX`. Lengths match `npts` and the ranges do not
    // overlap, so both slices may exist together. The C call writes them.
    let x = unsafe { std::slice::from_raw_parts_mut(x_ptr, x_len) };
    let w = unsafe { std::slice::from_raw_parts_mut(w_ptr, w_len) };
    let c_method: Option<CString> = match method.as_c_str() {
        None => None,
        Some(s) => Some(CString::new(s)?),
    };
    let method_ptr = match c_method.as_ref() {
        Some(value) => value.as_ptr(),
        None => ptr::null(),
    };
    let st = unsafe {
        gauss_jacobi_rule_c(
            npts as c_int,
            alpha,
            beta,
            x.as_mut_ptr(),
            w.as_mut_ptr(),
            method_ptr,
        )
    };
    let status = Status::from(st);
    if status != Status::Ok {
        return Err(Error::Library {
            status,
            msg: status.message(),
            method: method.as_c_str().map(str::to_string),
        });
    }
    Ok(())
}

/// Map host-accessible 1-D contiguous float64 DLPack v1.0 tensors from
/// `[-1, 1]` onto `[a, b]` without mutating inputs, returning newly owned
/// `dlpk::DLPackTensor` outputs.
///
/// Rejects non-host GPU tensors explicitly (never performs silent GPU-to-CPU
/// host copies), and rejects zero-length tensors, non-float64 data, rank
/// other than 1, non-unit stride, and lengths that do not fit in `i32` or
/// whose byte size exceeds `isize::MAX`.
#[cfg(all(feature = "native", feature = "dlpack"))]
pub fn gauss_jacobi_scale_dlpack(
    nodes: &dlpk::DLPackTensor,
    weights: &dlpk::DLPackTensor,
    alpha: f64,
    beta: f64,
    a: f64,
    b: f64,
) -> Result<(dlpk::DLPackTensor, dlpk::DLPackTensor), Error> {
    let x_slice = dlpack_host_f64_slice(nodes)?;
    let w_slice = dlpack_host_f64_slice(weights)?;
    let (xs, ws) = gauss_jacobi_scale(x_slice, w_slice, alpha, beta, a, b)?;
    Ok((vec_to_dlpack(xs)?, vec_to_dlpack(ws)?))
}

#[cfg(test)]
mod status_messages {
    use super::Status;

    #[test]
    fn method_and_bogaert_match_c_strings() {
        assert_eq!(
            Status::ErrMethod.message(),
            "unknown method (use auto|rec|gw|algo665|algo665_dc|sturm|glr|gst|bogaert)"
        );
        assert_eq!(
            Status::ErrBogaertAb.message(),
            "bogaert requires alpha=beta=0 (Gauss-Legendre only)"
        );
        assert_eq!(
            Status::ErrBounds.message(),
            "invalid interval or non-finite scaled node or weight"
        );
    }
}

#[cfg(all(test, feature = "dlpack"))]
mod dlpack_unit_tests {
    use super::vec_to_dlpack;
    use dlpk::sys::{DLDataTypeCode, DLDevice};

    #[test]
    fn vec_to_dlpack_is_zero_copy_float64_cpu() {
        let vals = vec![-0.5_f64, 0.0, 0.5];
        let orig_ptr = vals.as_ptr();
        let tensor = vec_to_dlpack(vals).expect("vec_to_dlpack");
        assert_eq!(tensor.shape(), &[3]);
        assert_eq!(tensor.device(), DLDevice::cpu());
        assert_eq!(tensor.dtype().code, DLDataTypeCode::kDLFloat);
        assert_eq!(tensor.dtype().bits, 64);
        assert_eq!(tensor.data_ptr::<f64>().unwrap(), orig_ptr);
    }
}

#[cfg(all(test, feature = "native"))]
mod tests {
    use super::*;

    #[test]
    fn auto_legendre_positive_weights() {
        let (x, w) = gauss_jacobi(32, 0.0, 0.0, Method::Auto).expect("auto");
        assert_eq!(x.len(), 32);
        assert!(w.iter().all(|&wi| wi > 0.0 && wi.is_finite()));
        assert!(x.iter().all(|&xi| xi > -1.0 && xi < 1.0 && xi.is_finite()));
        let s: f64 = w.iter().sum();
        assert!((s - 2.0).abs() < 1e-12);
    }

    #[test]
    fn glr_matches_algo665() {
        let (xg, wg) = gauss_jacobi(40, 0.5, 0.5, Method::Glr).unwrap();
        let (xa, wa) = gauss_jacobi(40, 0.5, 0.5, Method::Algo665).unwrap();
        // sort for comparison
        let mut ig: Vec<_> = (0..xg.len()).collect();
        ig.sort_by(|&i, &j| xg[i].partial_cmp(&xg[j]).unwrap());
        let mut ia: Vec<_> = (0..xa.len()).collect();
        ia.sort_by(|&i, &j| xa[i].partial_cmp(&xa[j]).unwrap());
        for k in 0..xg.len() {
            assert!((xg[ig[k]] - xa[ia[k]]).abs() < 1e-12);
            assert!((wg[ig[k]] - wa[ia[k]]).abs() < 1e-11);
        }
    }

    #[test]
    fn bogaert_non_legendre_errors() {
        let err = gauss_jacobi(32, 0.5, 0.0, Method::Bogaert).unwrap_err();
        match err {
            Error::Library { status, .. } => assert_eq!(status, Status::ErrBogaertAb),
            _ => panic!("unexpected"),
        }
    }

    #[test]
    fn scale_rejects_bad_lengths() {
        let err = gauss_jacobi_scale(&[0.0, 1.0], &[1.0], 0.0, 0.0, 0.0, 1.0).unwrap_err();
        let text = err.to_string();
        assert!(matches!(err, Error::ScaleLength), "{text}");
        assert!(text.contains("gauss_jacobi_scale"));
        assert!(text.contains("same length"));
        assert!(!text.contains("npts must be positive"), "{text}");
        let err = gauss_jacobi_scale(&[], &[], 0.0, 0.0, 0.0, 1.0).unwrap_err();
        let text = err.to_string();
        assert!(matches!(err, Error::ScaleNpts), "{text}");
        assert!(text.contains("gauss_jacobi_scale"));
        assert!(text.contains("npts must be positive"));
        assert!(!text.contains("gauss_jacobi_rule_c"), "{text}");
    }

    #[test]
    fn scale_alpha1023_weight_one_is_bounds() {
        let err = gauss_jacobi_scale(&[0.25], &[1.0], 1023.0, 0.0, -2.0, 2.0).unwrap_err();
        let text = err.to_string();
        match err {
            Error::Scale { status, .. } => assert_eq!(status, Status::ErrBounds),
            other => panic!("scale overflow reported as {other}: {text}"),
        }
        assert!(text.starts_with("gauss_jacobi_scale_c"), "{text}");
        assert!(text.contains("non-finite scaled node or weight"), "{text}");
        assert!(!text.contains("method="), "{text}");
        let pred = f64::from_bits(1.0f64.to_bits() - 1);
        let (_x, w) = gauss_jacobi_scale(&[0.25], &[pred], 1023.0, 0.0, -2.0, 2.0).unwrap();
        assert_eq!(w[0], f64::MAX);
    }

    #[test]
    fn scale_nan_node_is_bounds() {
        let err = gauss_jacobi_scale(&[f64::NAN], &[1.0], 0.0, 0.0, 0.0, 1.0).unwrap_err();
        let text = err.to_string();
        match err {
            Error::Scale { status, .. } => assert_eq!(status, Status::ErrBounds),
            other => panic!("NaN node reported as {other}: {text}"),
        }
        assert!(text.contains("non-finite scaled node or weight"), "{text}");
    }

    #[test]
    fn rule_rejects_nonfinite_alpha_and_beta() {
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let err = gauss_jacobi(8, bad, 0.0, Method::Auto).unwrap_err();
            match err {
                Error::Library { status, .. } => assert_eq!(status, Status::ErrAlpha),
                other => panic!("expected ErrAlpha for alpha={bad}, got {other}"),
            }
            let err = gauss_jacobi(8, 0.0, bad, Method::Rec).unwrap_err();
            match err {
                Error::Library { status, .. } => assert_eq!(status, Status::ErrBeta),
                other => panic!("expected ErrBeta for beta={bad}, got {other}"),
            }
        }
    }

    #[test]
    fn scale_wide_endpoint_is_exact() {
        let (x, w) = gauss_jacobi_scale(&[-1.0], &[0.0], 0.0, 0.0, -1.0, 1.0e16).unwrap();
        assert_eq!(x[0], -1.0);
        assert_eq!(w[0], 0.0);
        let (x, _) = gauss_jacobi_scale(&[1.0], &[0.0], 0.0, 0.0, -1.0e16, 1.0).unwrap();
        assert_eq!(x[0], 1.0);
    }
}
