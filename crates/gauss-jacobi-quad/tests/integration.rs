// BEGIN_HEADER
// -----------------------------------------------------------------------------
// Gauss-Jacobi Quadrature Implementation
// Authors: Rohit Goswami <rgoswami[at]ieee.org>
// Source: GaussJacobiQuad Library
// License: MIT
// GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
// -----------------------------------------------------------------------------
// END_HEADER
//! Integration tests require a built libgjp_cinterp (set GJP_CINTERP).
use gauss_jacobi_quad::{
    gauss_jacobi, gauss_jacobi_ends, gauss_jacobi_ends_log, gauss_jacobi_method_str, gauss_lobatto,
    Ends, Error, Method, RuleError, Status,
};

#[test]
fn bogaert_and_auto_agree_legendre() {
    // From n = 48 on the policy takes this method, so the values are the same.
    let auto = gauss_jacobi(48, 0.0, 0.0, Method::Auto).unwrap();
    assert_eq!(auto, gauss_jacobi(48, 0.0, 0.0, Method::Bogaert).unwrap());
    let (xa, wa) = gauss_jacobi(32, 0.0, 0.0, Method::Auto).unwrap();
    let (xb, wb) = gauss_jacobi(32, 0.0, 0.0, Method::Bogaert).unwrap();
    for i in 0..32 {
        assert!((xa[i] - xb[i]).abs() < 1e-14);
        assert!((wa[i] - wb[i]).abs() < 1e-14);
    }
}

#[test]
fn gst_is_the_policy_for_general_exponents() {
    let auto = gauss_jacobi(20, -0.3, 4.5, Method::Auto).unwrap();
    assert_eq!(auto, gauss_jacobi(20, -0.3, 4.5, Method::Gst).unwrap());
    assert_eq!(auto, gauss_jacobi_method_str(20, -0.3, 4.5, "gst").unwrap());
}

/// Distance of two values in units of the spacing at the second.
#[cfg(feature = "spectral")]
fn spacings(a: f64, b: f64) -> f64 {
    (a - b).abs() / (b.abs().next_up() - b.abs())
}

/// Both round the same double-double values, so they differ by one spacing at
/// most, and by a few in the functions that end with binary64 operations.
#[cfg(feature = "spectral")]
#[test]
fn rust_and_library_rules_agree() {
    use gauss_jacobi_quad::rules;
    let exponents = [
        (0.0, 0.0),
        (-0.5, 0.3),
        (20.0, 1.0),
        (-0.999999, 3.0),
        (0.0, 300.0),
    ];
    for (alpha, beta) in exponents {
        for ends in [Ends::None, Ends::Left, Ends::Right, Ends::Both] {
            for npts in [2, 3, 8, 33, 100, 257] {
                let what = format!("n={npts} alpha={alpha} beta={beta} {ends:?}");
                let a = gauss_jacobi_ends(npts, alpha, beta, ends).unwrap();
                let b = rules::gauss_jacobi_ends(npts, alpha, beta, ends).unwrap();
                let columns = [
                    (&a.nodes, &b.nodes, 1.0),
                    (&a.weights, &b.weights, 1.0),
                    (&a.one_minus_x, &b.one_minus_x, 1.0),
                    (&a.one_plus_x, &b.one_plus_x, 1.0),
                    (&a.barycentric_weights, &b.barycentric_weights, 4.0),
                ];
                for (p, q, units) in columns {
                    assert_eq!(p.len(), npts, "{what}");
                    assert!(
                        p.iter().zip(q).all(|(p, q)| spacings(*p, *q) <= units),
                        "{what}"
                    );
                }
                for (p, q) in a.log_weights.iter().zip(&b.log_weights) {
                    assert!(
                        (p - q).abs() <= 2.0 * f64::EPSILON * q.abs().max(1.0),
                        "{what}"
                    );
                }
            }
        }
    }
}

#[test]
fn library_rules_with_chosen_ends() {
    let rule = gauss_jacobi_ends(3, 0.0, 0.0, Ends::Both).unwrap();
    let third = 1.0 / 3.0;
    assert_eq!(rule.nodes, [-1.0, 0.0, 1.0]);
    assert_eq!(rule.weights, [third, 4.0 * third, third]);
    assert_eq!(rule.one_minus_x, [2.0, 1.0, 0.0]);
    assert_eq!(rule.one_plus_x, [0.0, 1.0, 2.0]);
    assert_eq!(rule.barycentric_weights, [0.5, -1.0, 0.5]);

    // The weights sum to 2^3001 / 3001.
    let (alpha, beta) = (3000.0, 0.0);
    let bounds = RuleError::Bounds { alpha, beta };
    assert_eq!(gauss_jacobi_ends(4, alpha, beta, Ends::Left), Err(bounds));
    let rule = gauss_jacobi_ends_log(4, alpha, beta, Ends::Left).unwrap();
    assert!(rule.weights.is_empty());
    assert!(rule.log_weights.iter().all(|w| w.is_finite()));

    let npts = |npts, minimum| Err(RuleError::Npts { npts, minimum });
    assert_eq!(gauss_jacobi_ends(0, 0.0, 0.0, Ends::None), npts(0, 1));
    assert_eq!(gauss_jacobi_ends(1, 0.0, 0.0, Ends::Both), npts(1, 2));
    assert_eq!(
        gauss_jacobi_ends(usize::MAX, 0.0, 0.0, Ends::Right),
        npts(usize::MAX, 1)
    );
    let alpha = -1.0;
    assert_eq!(
        gauss_jacobi_ends(4, alpha, 0.0, Ends::None),
        Err(RuleError::Alpha { alpha })
    );
    assert!(matches!(
        gauss_jacobi_ends(4, 0.0, f64::NAN, Ends::None),
        Err(RuleError::Beta { .. })
    ));
}

#[test]
fn method_str_sturm() {
    let (x, w) = gauss_jacobi_method_str(24, 0.5, 0.5, "sturm").unwrap();
    assert_eq!(x.len(), 24);
    assert!(w.iter().all(|&wi| wi > 0.0));
}

#[cfg(feature = "dlpack")]
#[test]
fn dlpack_rule_into_and_scale_roundtrip() {
    use gauss_jacobi_quad::dlpk::sys::{DLDataTypeCode, DLDevice};
    use gauss_jacobi_quad::{
        gauss_jacobi_dlpack, gauss_jacobi_into_dlpack, gauss_jacobi_scale_dlpack, vec_to_dlpack,
    };

    let (x_dl, w_dl) = gauss_jacobi_dlpack(32, 0.5, 1.5, Method::Auto).unwrap();
    assert_eq!(x_dl.shape(), &[32]);
    assert_eq!(w_dl.shape(), &[32]);
    assert_eq!(x_dl.device(), DLDevice::cpu());
    assert_eq!(x_dl.dtype().code, DLDataTypeCode::kDLFloat);
    assert_eq!(x_dl.dtype().bits, 64);

    // Zero-allocation write directly into caller-owned DLPack buffers.
    // vec_to_dlpack sets IS_COPIED (sole consumer ownership in dlpk 0.4.1).
    let mut x_dst = vec_to_dlpack(vec![0.0_f64; 32]).unwrap();
    let mut w_dst = vec_to_dlpack(vec![0.0_f64; 32]).unwrap();
    assert!(x_dst.is_copied());
    assert!(w_dst.is_copied());
    gauss_jacobi_into_dlpack(32, 0.5, 1.5, Method::Auto, &mut x_dst, &mut w_dst).unwrap();
    let x_ref = unsafe { std::slice::from_raw_parts(x_dl.data_ptr::<f64>().unwrap(), 32) };
    let w_ref = unsafe { std::slice::from_raw_parts(w_dl.data_ptr::<f64>().unwrap(), 32) };
    let x_in = unsafe { std::slice::from_raw_parts(x_dst.data_ptr::<f64>().unwrap(), 32) };
    let w_in = unsafe { std::slice::from_raw_parts(w_dst.data_ptr::<f64>().unwrap(), 32) };
    assert_eq!(x_in, x_ref);
    assert_eq!(w_in, w_ref);

    let (xs_dl, ws_dl) = gauss_jacobi_scale_dlpack(&x_dl, &w_dl, 0.5, 1.5, 0.0, 2.0).unwrap();
    assert_eq!(xs_dl.shape(), &[32]);
    assert_eq!(ws_dl.shape(), &[32]);
    let xs_ptr = xs_dl.data_ptr::<f64>().unwrap();
    let ws_ptr = ws_dl.data_ptr::<f64>().unwrap();
    let xs = unsafe { std::slice::from_raw_parts(xs_ptr, 32) };
    let ws = unsafe { std::slice::from_raw_parts(ws_ptr, 32) };
    assert!(xs.iter().all(|&v| v > 0.0 && v < 2.0));
    assert!(ws.iter().all(|&v| v > 0.0 && v.is_finite()));

    // Non-zero aligned byte_offset and READ_ONLY / GPU device rejections
    use gauss_jacobi_quad::dlpk::sys::{
        DLDataType, DLDeviceType, DLManagedTensorVersioned, DLPackVersion, DLTensor,
        DLPACK_FLAG_BITMASK_READ_ONLY,
    };
    use gauss_jacobi_quad::dlpk::DLPackTensor;

    let mut padded_x = vec![-99.0_f64; 34];
    let mut padded_w = vec![-99.0_f64; 34];
    let mut shape_x = [32_i64];
    let mut shape_w = [32_i64];
    let mut stride_x = [1_i64];
    let mut stride_w = [1_i64];
    let make_tensor = |buf: &mut [f64],
                       shape: &mut [i64; 1],
                       stride: &mut [i64; 1],
                       device_type: DLDeviceType,
                       flags: u64,
                       byte_offset: u64| {
        let managed = Box::new(DLManagedTensorVersioned {
            version: DLPackVersion { major: 1, minor: 0 },
            manager_ctx: std::ptr::null_mut(),
            deleter: Some({
                unsafe extern "C" fn free_box(p: *mut DLManagedTensorVersioned) {
                    if !p.is_null() {
                        drop(unsafe { Box::from_raw(p) });
                    }
                }
                free_box
            }),
            flags,
            dl_tensor: DLTensor {
                data: buf.as_mut_ptr().cast(),
                device: DLDevice {
                    device_type,
                    device_id: 0,
                },
                ndim: 1,
                dtype: DLDataType {
                    code: DLDataTypeCode::kDLFloat,
                    bits: 64,
                    lanes: 1,
                },
                shape: shape.as_mut_ptr(),
                strides: stride.as_mut_ptr(),
                byte_offset,
            },
        });
        unsafe { DLPackTensor::from_ptr(Box::into_raw(managed)) }
    };

    let mut ox = make_tensor(
        &mut padded_x,
        &mut shape_x,
        &mut stride_x,
        DLDeviceType::kDLCUDAHost,
        0,
        std::mem::size_of::<f64>() as u64,
    );
    let mut ow = make_tensor(
        &mut padded_w,
        &mut shape_w,
        &mut stride_w,
        DLDeviceType::kDLCUDAHost,
        0,
        std::mem::size_of::<f64>() as u64,
    );
    gauss_jacobi_into_dlpack(32, 0.5, 1.5, Method::Auto, &mut ox, &mut ow).unwrap();
    let (xs_off, ws_off) = gauss_jacobi_scale_dlpack(&ox, &ow, 0.5, 1.5, 0.0, 2.0).unwrap();
    drop(ox);
    drop(ow);
    assert_eq!(padded_x[0], -99.0);
    assert_eq!(padded_w[0], -99.0);
    assert_eq!(&padded_x[1..33], x_ref);
    assert_eq!(&padded_w[1..33], w_ref);
    let xs_off_s = unsafe { std::slice::from_raw_parts(xs_off.data_ptr::<f64>().unwrap(), 32) };
    let ws_off_s = unsafe { std::slice::from_raw_parts(ws_off.data_ptr::<f64>().unwrap(), 32) };
    assert_eq!(xs_off_s, xs);
    assert_eq!(ws_off_s, ws);

    let mut ro_x = make_tensor(
        &mut padded_x,
        &mut shape_x,
        &mut stride_x,
        DLDeviceType::kDLCPU,
        DLPACK_FLAG_BITMASK_READ_ONLY,
        0,
    );
    let mut ok_w = make_tensor(
        &mut padded_w,
        &mut shape_w,
        &mut stride_w,
        DLDeviceType::kDLCPU,
        0,
        0,
    );
    assert!(gauss_jacobi_into_dlpack(32, 0.5, 1.5, Method::Auto, &mut ro_x, &mut ok_w).is_err());

    let mut gpu_x = make_tensor(
        &mut padded_x,
        &mut shape_x,
        &mut stride_x,
        DLDeviceType::kDLCUDA,
        0,
        0,
    );
    assert!(gauss_jacobi_into_dlpack(32, 0.5, 1.5, Method::Auto, &mut gpu_x, &mut ok_w).is_err());
    assert!(gauss_jacobi_scale_dlpack(&gpu_x, &ok_w, 0.5, 1.5, 0.0, 2.0).is_err());
}

/// Build a DLPack v1 tensor. `shape` and `strides` must outlive the result.
/// The deleter frees only the managed header, not `data`.
#[cfg(feature = "dlpack")]
fn managed_tensor(
    data: *mut std::ffi::c_void,
    shape: &mut [i64],
    strides: Option<&mut [i64]>,
    device_type: gauss_jacobi_quad::dlpk::sys::DLDeviceType,
    flags: u64,
    code: gauss_jacobi_quad::dlpk::sys::DLDataTypeCode,
    bits: u8,
) -> gauss_jacobi_quad::dlpk::DLPackTensor {
    use gauss_jacobi_quad::dlpk::sys::{
        DLDataType, DLDevice, DLManagedTensorVersioned, DLPackVersion, DLTensor,
    };
    use gauss_jacobi_quad::dlpk::DLPackTensor;

    let shape_ptr = if shape.is_empty() {
        std::ptr::null_mut()
    } else {
        shape.as_mut_ptr()
    };
    let strides_ptr = match strides {
        Some(values) => values.as_mut_ptr(),
        None => std::ptr::null_mut(),
    };
    let managed = Box::new(DLManagedTensorVersioned {
        version: DLPackVersion { major: 1, minor: 0 },
        manager_ctx: std::ptr::null_mut(),
        deleter: Some({
            unsafe extern "C" fn free_box(p: *mut DLManagedTensorVersioned) {
                if !p.is_null() {
                    drop(unsafe { Box::from_raw(p) });
                }
            }
            free_box
        }),
        flags,
        dl_tensor: DLTensor {
            data,
            device: DLDevice {
                device_type,
                device_id: 0,
            },
            ndim: shape.len() as i32,
            dtype: DLDataType {
                code,
                bits,
                lanes: 1,
            },
            shape: shape_ptr,
            strides: strides_ptr,
            byte_offset: 0,
        },
    });
    unsafe { DLPackTensor::from_ptr(Box::into_raw(managed)) }
}

#[cfg(feature = "dlpack")]
#[test]
fn dlpack_rejects_bad_tensors() {
    use gauss_jacobi_quad::dlpk::sys::{
        DLDataTypeCode, DLDeviceType, DLPACK_FLAG_BITMASK_IS_COPIED, DLPACK_FLAG_BITMASK_READ_ONLY,
    };
    use gauss_jacobi_quad::{
        gauss_jacobi_into_dlpack, gauss_jacobi_scale_dlpack, vec_to_dlpack, Error, Method, Status,
    };

    let owned = vec_to_dlpack(vec![0.0_f64; 4]).unwrap();
    assert!(owned.is_copied());
    assert_eq!(owned.flags(), DLPACK_FLAG_BITMASK_IS_COPIED);

    let mut cpu = [0.0_f64; 16];
    let mut shape_ro = [4_i64];
    let mut stride_ro = [1_i64];
    let mut shape_ok = [4_i64];
    let mut stride_ok = [1_i64];
    let mut ro = managed_tensor(
        cpu.as_mut_ptr().cast(),
        &mut shape_ro,
        Some(&mut stride_ro),
        DLDeviceType::kDLCPU,
        DLPACK_FLAG_BITMASK_READ_ONLY | DLPACK_FLAG_BITMASK_IS_COPIED,
        DLDataTypeCode::kDLFloat,
        64,
    );
    let mut ok = managed_tensor(
        cpu.as_mut_ptr().cast(),
        &mut shape_ok,
        Some(&mut stride_ok),
        DLDeviceType::kDLCPU,
        0,
        DLDataTypeCode::kDLFloat,
        64,
    );
    let err = gauss_jacobi_into_dlpack(4, 0.0, 0.0, Method::Auto, &mut ro, &mut ok).unwrap_err();
    assert!(err.to_string().contains("READ_ONLY"), "{err}");
    drop(ro);
    drop(ok);

    let mut shape_gpu = [4_i64];
    let mut stride_gpu = [1_i64];
    let mut gpu = managed_tensor(
        cpu.as_mut_ptr().cast(),
        &mut shape_gpu,
        Some(&mut stride_gpu),
        DLDeviceType::kDLROCM,
        0,
        DLDataTypeCode::kDLFloat,
        64,
    );
    let err = gauss_jacobi_scale_dlpack(&gpu, &gpu, 0.0, 0.0, 0.0, 1.0).unwrap_err();
    assert!(err.to_string().contains("silent GPU-to-CPU"), "{err}");
    let mut w_ok = vec_to_dlpack(vec![0.0_f64; 4]).unwrap();
    let err = gauss_jacobi_into_dlpack(4, 0.0, 0.0, Method::Auto, &mut gpu, &mut w_ok).unwrap_err();
    assert!(err.to_string().contains("silent GPU-to-CPU"), "{err}");
    drop(gpu);

    let mut shape_rank = [2_i64, 4];
    let mut stride_rank = [4_i64, 1];
    let mut rank = managed_tensor(
        cpu.as_mut_ptr().cast(),
        &mut shape_rank,
        Some(&mut stride_rank),
        DLDeviceType::kDLCPU,
        0,
        DLDataTypeCode::kDLFloat,
        64,
    );
    let err = gauss_jacobi_scale_dlpack(&rank, &rank, 0.0, 0.0, 0.0, 1.0).unwrap_err();
    assert!(err.to_string().contains("ndim=2"), "{err}");
    let mut w_rank = vec_to_dlpack(vec![0.0_f64; 4]).unwrap();
    let err =
        gauss_jacobi_into_dlpack(4, 0.0, 0.0, Method::Auto, &mut rank, &mut w_rank).unwrap_err();
    assert!(err.to_string().contains("ndim=2"), "{err}");
    drop(rank);

    let mut shape0: [i64; 0] = [];
    let scalar = managed_tensor(
        cpu.as_mut_ptr().cast(),
        &mut shape0,
        None,
        DLDeviceType::kDLCPU,
        0,
        DLDataTypeCode::kDLFloat,
        64,
    );
    let err = gauss_jacobi_scale_dlpack(&scalar, &scalar, 0.0, 0.0, 0.0, 1.0).unwrap_err();
    assert!(err.to_string().contains("ndim=0"), "{err}");
    drop(scalar);

    let mut shape_f32 = [4_i64];
    let mut stride_f32 = [1_i64];
    let f32_tensor = managed_tensor(
        cpu.as_mut_ptr().cast(),
        &mut shape_f32,
        Some(&mut stride_f32),
        DLDeviceType::kDLCPU,
        0,
        DLDataTypeCode::kDLFloat,
        32,
    );
    let err = gauss_jacobi_scale_dlpack(&f32_tensor, &f32_tensor, 0.0, 0.0, 0.0, 1.0).unwrap_err();
    assert!(err.to_string().contains("bits=32"), "{err}");
    drop(f32_tensor);

    let mut shape_i64 = [4_i64];
    let mut stride_i64 = [1_i64];
    let mut ints = managed_tensor(
        cpu.as_mut_ptr().cast(),
        &mut shape_i64,
        Some(&mut stride_i64),
        DLDeviceType::kDLCPU,
        0,
        DLDataTypeCode::kDLInt,
        64,
    );
    let mut w_f64 = vec_to_dlpack(vec![0.0_f64; 4]).unwrap();
    let err =
        gauss_jacobi_into_dlpack(4, 0.0, 0.0, Method::Auto, &mut ints, &mut w_f64).unwrap_err();
    assert!(err.to_string().contains("kDLInt"), "{err}");
    drop(ints);

    let mut shape_st = [4_i64];
    let mut stride_st = [2_i64];
    let mut strided = managed_tensor(
        cpu.as_mut_ptr().cast(),
        &mut shape_st,
        Some(&mut stride_st),
        DLDeviceType::kDLCPU,
        0,
        DLDataTypeCode::kDLFloat,
        64,
    );
    let err = gauss_jacobi_scale_dlpack(&strided, &strided, 0.0, 0.0, 0.0, 1.0).unwrap_err();
    assert!(err.to_string().contains("stride 2"), "{err}");
    let mut w_st = vec_to_dlpack(vec![0.0_f64; 4]).unwrap();
    let err =
        gauss_jacobi_into_dlpack(4, 0.0, 0.0, Method::Auto, &mut strided, &mut w_st).unwrap_err();
    assert!(err.to_string().contains("stride 2"), "{err}");
    drop(strided);

    let mut x_short = vec_to_dlpack(vec![0.0_f64; 8]).unwrap();
    let mut w_short = vec_to_dlpack(vec![0.0_f64; 4]).unwrap();
    let err = gauss_jacobi_into_dlpack(8, 0.0, 0.0, Method::Auto, &mut x_short, &mut w_short)
        .unwrap_err();
    let text = err.to_string();
    assert!(text.contains("must match npts"), "{text}");
    assert!(text.contains("(8, 4)"), "{text}");

    let x_len = vec_to_dlpack(vec![0.0_f64; 4]).unwrap();
    let w_len = vec_to_dlpack(vec![0.0_f64; 3]).unwrap();
    let err = gauss_jacobi_scale_dlpack(&x_len, &w_len, 0.0, 0.0, 0.0, 1.0).unwrap_err();
    assert!(matches!(err, Error::ScaleLength), "{err}");

    let mut alias_x_shape = [8_i64];
    let mut alias_w_shape = [8_i64];
    let mut alias_x_stride = [1_i64];
    let mut alias_w_stride = [1_i64];
    let mut alias_x = managed_tensor(
        cpu.as_mut_ptr().cast(),
        &mut alias_x_shape,
        Some(&mut alias_x_stride),
        DLDeviceType::kDLCPU,
        0,
        DLDataTypeCode::kDLFloat,
        64,
    );
    let mut alias_w = managed_tensor(
        cpu.as_mut_ptr().cast(),
        &mut alias_w_shape,
        Some(&mut alias_w_stride),
        DLDeviceType::kDLCPU,
        0,
        DLDataTypeCode::kDLFloat,
        64,
    );
    let err = gauss_jacobi_into_dlpack(8, 0.0, 0.0, Method::Auto, &mut alias_x, &mut alias_w)
        .unwrap_err();
    assert!(err.to_string().contains("overlap"), "{err}");
    drop(alias_x);
    drop(alias_w);

    let mut part_x_shape = [8_i64];
    let mut part_w_shape = [8_i64];
    let mut part_x_stride = [1_i64];
    let mut part_w_stride = [1_i64];
    let part_w_ptr = unsafe { cpu.as_mut_ptr().add(4) };
    let mut part_x = managed_tensor(
        cpu.as_mut_ptr().cast(),
        &mut part_x_shape,
        Some(&mut part_x_stride),
        DLDeviceType::kDLCPU,
        0,
        DLDataTypeCode::kDLFloat,
        64,
    );
    let mut part_w = managed_tensor(
        part_w_ptr.cast(),
        &mut part_w_shape,
        Some(&mut part_w_stride),
        DLDeviceType::kDLCPU,
        0,
        DLDataTypeCode::kDLFloat,
        64,
    );
    let err =
        gauss_jacobi_into_dlpack(8, 0.0, 0.0, Method::Auto, &mut part_x, &mut part_w).unwrap_err();
    assert!(err.to_string().contains("overlap"), "{err}");
    drop(part_x);
    drop(part_w);

    let empty_x = vec_to_dlpack(Vec::<f64>::new()).unwrap();
    let empty_w = vec_to_dlpack(Vec::<f64>::new()).unwrap();
    let err = gauss_jacobi_scale_dlpack(&empty_x, &empty_w, 0.0, 0.0, 0.0, 1.0).unwrap_err();
    assert!(err.to_string().contains("zero-length"), "{err}");
    let mut empty_xi = vec_to_dlpack(Vec::<f64>::new()).unwrap();
    let mut empty_wi = vec_to_dlpack(Vec::<f64>::new()).unwrap();
    let err = gauss_jacobi_into_dlpack(4, 0.0, 0.0, Method::Auto, &mut empty_xi, &mut empty_wi)
        .unwrap_err();
    assert!(err.to_string().contains("zero-length"), "{err}");

    let mut npts_x = vec_to_dlpack(vec![0.0_f64; 1]).unwrap();
    let mut npts_w = vec_to_dlpack(vec![0.0_f64; 1]).unwrap();
    let err =
        gauss_jacobi_into_dlpack(0, 0.0, 0.0, Method::Auto, &mut npts_x, &mut npts_w).unwrap_err();
    match err {
        Error::Library { status, .. } => assert_eq!(status, Status::ErrNpts),
        other => panic!("zero npts reported as {other}"),
    }

    let mut huge_buf = [0.0_f64; 1];
    let mut huge_shape = [(i32::MAX as i64) + 1];
    let mut huge_stride = [1_i64];
    let mut huge = managed_tensor(
        huge_buf.as_mut_ptr().cast(),
        &mut huge_shape,
        Some(&mut huge_stride),
        DLDeviceType::kDLCPU,
        0,
        DLDataTypeCode::kDLFloat,
        64,
    );
    let err = gauss_jacobi_scale_dlpack(&huge, &huge, 0.0, 0.0, 0.0, 1.0).unwrap_err();
    assert!(err.to_string().contains("i32::MAX"), "{err}");
    let mut huge_w = vec_to_dlpack(vec![0.0_f64; 1]).unwrap();
    let err =
        gauss_jacobi_into_dlpack(1, 0.0, 0.0, Method::Auto, &mut huge, &mut huge_w).unwrap_err();
    assert!(err.to_string().contains("i32::MAX"), "{err}");
    drop(huge);

    // On 32-bit, a length can fit in i32 and still overflow isize as bytes.
    let n_isize = (isize::MAX as usize) / std::mem::size_of::<f64>() + 1;
    if n_isize <= i32::MAX as usize {
        let mut buf = [0.0_f64; 1];
        let mut shape = [i64::try_from(n_isize).unwrap()];
        let mut stride = [1_i64];
        let wide = managed_tensor(
            buf.as_mut_ptr().cast(),
            &mut shape,
            Some(&mut stride),
            DLDeviceType::kDLCPU,
            0,
            DLDataTypeCode::kDLFloat,
            64,
        );
        let err = gauss_jacobi_scale_dlpack(&wide, &wide, 0.0, 0.0, 0.0, 1.0).unwrap_err();
        assert!(err.to_string().contains("isize::MAX"), "{err}");
        drop(wide);
    }

    let mut neg_shape = [-1_i64];
    let mut neg_stride = [1_i64];
    let mut neg_buf = [0.0_f64; 1];
    let neg = managed_tensor(
        neg_buf.as_mut_ptr().cast(),
        &mut neg_shape,
        Some(&mut neg_stride),
        DLDeviceType::kDLCPU,
        0,
        DLDataTypeCode::kDLFloat,
        64,
    );
    let err = gauss_jacobi_scale_dlpack(&neg, &neg, 0.0, 0.0, 0.0, 1.0).unwrap_err();
    assert!(err.to_string().contains("non-negative"), "{err}");
    drop(neg);
}

#[test]
fn lobatto_endpoints_odd_moment_and_small_n() {
    for &n in &[2usize, 3, 4, 8, 64] {
        let (x, w) = gauss_lobatto(n, Method::Auto).unwrap();
        assert_eq!(x.len(), n);
        assert_eq!(w.len(), n);
        assert_eq!(x[0], -1.0);
        assert_eq!(x[n - 1], 1.0);
        assert!(x.windows(2).all(|pair| pair[0] < pair[1]));
        assert!(w.iter().all(|wi| wi.is_finite() && *wi > 0.0));
        let sum: f64 = w.iter().sum();
        assert!((sum - 2.0).abs() < 1e-10, "n={n} sum={sum}");
        for i in 0..n / 2 {
            assert!((x[i] + x[n - 1 - i]).abs() < 1e-12);
            assert!((w[i] - w[n - 1 - i]).abs() < 1e-12);
        }
        let p = (2 * n - 3) as i32;
        let quad: f64 = x.iter().zip(w.iter()).map(|(xi, wi)| wi * xi.powi(p)).sum();
        assert!(quad.abs() < 1e-8, "n={n} p={p} quad={quad}");
    }

    let (x, w) = gauss_lobatto(3, Method::Rec).unwrap();
    assert!(x[1].abs() < 1e-12);
    assert!((w[0] - 1.0 / 3.0).abs() < 1e-12);
    assert!((w[1] - 4.0 / 3.0).abs() < 1e-12);

    let (x, w) = gauss_lobatto(4, Method::Glr).unwrap();
    let s = 0.2_f64.sqrt();
    assert!((x[1] + s).abs() < 1e-12);
    assert!((x[2] - s).abs() < 1e-12);
    assert!((w[0] - 1.0 / 6.0).abs() < 1e-12);
    assert!((w[1] - 5.0 / 6.0).abs() < 1e-12);

    let (xa, wa) = gauss_lobatto(8, Method::Auto).unwrap();
    let (xr, wr) = gauss_lobatto(8, Method::Rec).unwrap();
    for i in 0..8 {
        assert!((xa[i] - xr[i]).abs() < 1e-11);
        assert!((wa[i] - wr[i]).abs() < 1e-11);
    }

    for &n in &[0usize, 1] {
        let err = gauss_lobatto(n, Method::Auto).unwrap_err();
        let text = err.to_string();
        match err {
            Error::Lobatto { status, .. } => assert_eq!(status, Status::ErrNpts),
            other => panic!("n={n} reported as {other}: {text}"),
        }
        assert!(text.contains("gauss_lobatto_rule_c"), "{text}");
    }
}

#[cfg(feature = "dlpack")]
#[test]
fn lobatto_dlpack_shape() {
    use gauss_jacobi_quad::gauss_lobatto_dlpack;

    let (x, w) = gauss_lobatto_dlpack(8, Method::Auto).unwrap();
    assert_eq!(x.shape(), &[8]);
    assert_eq!(w.shape(), &[8]);
}
