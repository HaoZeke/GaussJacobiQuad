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
use gauss_jacobi_quad::{gauss_jacobi, gauss_jacobi_method_str, Method};

#[test]
fn bogaert_and_auto_agree_legendre() {
    let (xa, wa) = gauss_jacobi(32, 0.0, 0.0, Method::Auto).unwrap();
    let (xb, wb) = gauss_jacobi(32, 0.0, 0.0, Method::Bogaert).unwrap();
    for i in 0..32 {
        assert!((xa[i] - xb[i]).abs() < 1e-14);
        assert!((wa[i] - wb[i]).abs() < 1e-14);
    }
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

    // Zero-allocation write directly into caller-owned DLPack buffers
    let mut x_dst = vec_to_dlpack(vec![0.0_f64; 32]).unwrap();
    let mut w_dst = vec_to_dlpack(vec![0.0_f64; 32]).unwrap();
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
