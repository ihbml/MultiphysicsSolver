// CFDSolver M3 Unlit Scientific WGSL Shader:
// - ZERO lighting, ZERO ACES tonemapping, ZERO alpha transparency on active scalar fields!
// - Bit-exact lookup against the 256x1 RGBA8 Oklab LUT used by the vertical egui Legend.
// - Supports flat per-cell quality (`@interpolate(flat)`), discrete iso-contour lines,
//   automatic collision-free NaN/Inf signal color, diagonal OOR screen-space hatching,
//   and section-plane clipping with Amber (#FEC40B) rim & hatched cutaway interior.

struct FrameUniforms {
    view_proj: mat4x4<f32>,
    inv_view_proj: mat4x4<f32>,
    view: mat4x4<f32>,
    camera_eye_rel: vec4<f32>,
    params: vec4<f32>,
    selection: vec4<u32>,
};

struct SciUniforms {
    range: vec4<f32>,        // x = min_val, y = max_val, z = bands, w = rim_width
    flags: vec4<u32>,        // x = bitmask (1=flat, 2=iso, 4=oor, 8=clip, 16=cap_hatch, 32=wipe, 64=lic, 128=wire, 256=log_scale), y = wipe_x_px
    plane_origin: vec4<f32>, // xyz = clip plane point relative to render origin
    plane_normal: vec4<f32>, // xyz = unit outward normal of discarded half-space
    nan_color: vec4<f32>,    // rgb = linear NaN/Inf signal color picked via max Oklab dE
};

@group(0) @binding(0) var<uniform> frame: FrameUniforms;

@group(1) @binding(0) var<storage, read> positions: array<vec4<f32>>;
@group(1) @binding(1) var<storage, read> normals: array<vec4<f32>>;
@group(1) @binding(2) var<storage, read> indices: array<u32>;
@group(1) @binding(3) var<storage, read> tri_group: array<u32>;
@group(1) @binding(4) var<storage, read> face_style: array<u32>;

@group(2) @binding(0) var<uniform> sci: SciUniforms;
@group(2) @binding(1) var lut_tex: texture_2d<f32>;
@group(2) @binding(2) var lut_smp: sampler;
@group(2) @binding(3) var<storage, read> vert_scalar: array<f32>;
@group(2) @binding(4) var<storage, read> cell_scalar: array<f32>;

struct SciOut {
    @builtin(position) clip_pos: vec4<f32>,
    @location(0) world_pos: vec3<f32>,
    @location(1) world_normal: vec3<f32>,
    @location(2) smooth_val: f32,
    @location(3) @interpolate(flat) flat_val: f32,
    @location(4) bary: vec3<f32>,
    @location(5) @interpolate(flat) style_flag: u32,
};

@vertex
fn vs_sci(@builtin(vertex_index) vid: u32) -> SciOut {
    let tri_id = vid / 3u;
    let v_idx = indices[vid];
    let pos = positions[v_idx].xyz;
    let nrm = normals[v_idx].xyz;
    let corner = vid % 3u;
    var bary = vec3<f32>(0.0, 0.0, 1.0);
    if corner == 0u {
        bary = vec3<f32>(1.0, 0.0, 0.0);
    } else if corner == 1u {
        bary = vec3<f32>(0.0, 1.0, 0.0);
    }

    var out: SciOut;
    out.world_pos = pos;
    out.world_normal = nrm;
    out.clip_pos = frame.view_proj * vec4<f32>(pos, 1.0);
    out.smooth_val = vert_scalar[v_idx];
    out.flat_val = cell_scalar[tri_id];
    out.bary = bary;
    out.style_flag = face_style[tri_id];
    return out;
}

fn hash31(p: vec3<f32>) -> f32 {
    var q = fract(p * 0.1031);
    let d = dot(q, q.zyx + vec3<f32>(31.32));
    q = q + vec3<f32>(d);
    return fract((q.x + q.y) * q.z);
}

fn noise3(p: vec3<f32>) -> f32 {
    let i = floor(p);
    let f = fract(p);
    let u = f * f * (3.0 - 2.0 * f);
    let n000 = hash31(i + vec3<f32>(0.0, 0.0, 0.0));
    let n100 = hash31(i + vec3<f32>(1.0, 0.0, 0.0));
    let n010 = hash31(i + vec3<f32>(0.0, 1.0, 0.0));
    let n110 = hash31(i + vec3<f32>(1.0, 1.0, 0.0));
    let n001 = hash31(i + vec3<f32>(0.0, 0.0, 1.0));
    let n101 = hash31(i + vec3<f32>(1.0, 0.0, 1.0));
    let n011 = hash31(i + vec3<f32>(0.0, 1.0, 1.0));
    let n111 = hash31(i + vec3<f32>(1.0, 1.0, 1.0));
    let nx00 = mix(n000, n100, u.x);
    let nx10 = mix(n010, n110, u.x);
    let nx01 = mix(n001, n101, u.x);
    let nx11 = mix(n011, n111, u.x);
    return mix(mix(nx00, nx10, u.y), mix(nx01, nx11, u.y), u.z);
}

fn matcap_clay_lic(n_world: vec3<f32>, pos_w: vec3<f32>, lic_on: bool) -> vec3<f32> {
    let nv = normalize((frame.view * vec4<f32>(n_world, 0.0)).xyz);
    let u = nv.x * 0.5 + 0.5;
    let v = nv.y * 0.5 + 0.5;
    let r = clamp(length(nv.xy), 0.0, 1.0);
    let shadow_col = vec3<f32>(0.055, 0.062, 0.076);
    let mid_col = vec3<f32>(0.26, 0.285, 0.325);
    let lit_col = vec3<f32>(0.54, 0.575, 0.63);
    let base_grad = mix(
        mix(shadow_col, mid_col, smoothstep(0.08, 0.52, v)),
        lit_col,
        smoothstep(0.46, 0.94, v),
    );
    let key_strip = smoothstep(0.68, 0.85, v) * smoothstep(0.0, 0.62, 1.0 - abs(u - 0.44) * 1.55) * 0.28;
    let rim = pow(r, 3.0) * 0.14;
    var col = base_grad + vec3<f32>(key_strip + rim);
    if lic_on {
        // 11-tap tangential 3D-noise Line Integral Convolution along chordwise streamline
        let flow = vec3<f32>(1.0, 0.08 * sin(pos_w.x * 28.0), 0.12 * cos(pos_w.y * 18.0));
        let proj = flow - n_world * dot(flow, n_world);
        let proj_len = length(proj);
        var t = vec3<f32>(1.0, 0.0, 0.0);
        if proj_len > 1.0e-4 {
            t = proj / proj_len;
        } else {
            let fb = cross(n_world, vec3<f32>(0.0, 0.0, 1.0));
            let fb_len = length(fb);
            t = select(vec3<f32>(0.0, 1.0, 0.0), fb / max(fb_len, 1.0e-5), fb_len > 1.0e-4);
        }
        let base_p = pos_w * 1400.0;
        var acc = 0.0;
        var wsum = 0.0;
        for (var k: i32 = -5; k <= 5; k = k + 1) {
            let fk = f32(k);
            let w = 0.5 * (1.0 + cos(3.14159265 * fk / 6.0));
            acc += noise3(base_p + t * (fk * 0.72)) * w;
            wsum += w;
        }
        let streak = smoothstep(0.31, 0.69, acc / max(wsum, 1.0e-5));
        col = col * mix(0.62, 1.24, streak);
    }
    return col;
}

fn norm_scalar(val: f32, lo: f32, hi: f32, log_on: bool) -> f32 {
    let lin = (val - lo) / max(hi - lo, 1.0e-12);
    let lo_safe = max(lo, 1.0e-6);
    let l_lo = log(lo_safe);
    let l_hi = log(max(hi, lo_safe + 1.0e-6));
    let lg = (log(max(val, 1.0e-6)) - l_lo) / max(l_hi - l_lo, 1.0e-6);
    return select(lin, lg, log_on && lo >= 0.0);
}

@fragment
fn fs_sci(in: SciOut, @builtin(front_facing) front_facing: bool) -> @location(0) vec4<f32> {
    let mask = sci.flags.x;
    let is_flat = (mask & 1u) != 0u;
    let show_iso = (mask & 2u) != 0u;
    let oor_hatch = (mask & 4u) != 0u;
    let clip_on = (mask & 8u) != 0u;
    let cap_hatch = (mask & 16u) != 0u;
    let wipe_on = (mask & 32u) != 0u;
    let lic_on = (mask & 64u) != 0u;
    let wire_on = (mask & 128u) != 0u;
    let log_scale = (mask & 256u) != 0u;

    // Evaluate screen-space derivatives in uniform control flow prior to any branch/discard
    let val = select(in.smooth_val, in.flat_val, is_flat);
    let is_nan = !(val == val) || abs(val) > 1.0e30;
    let safe_val = select(val, sci.range.x, is_nan);
    let t_raw = norm_scalar(safe_val, sci.range.x, sci.range.y, log_scale);
    let t = clamp(t_raw, 0.0, 1.0);
    let bands = sci.range.z;
    let q = t * bands;
    let fw_q = max(fwidth(q), 1.0e-4);
    let d_bary = min(min(in.bary.x, in.bary.y), in.bary.z);
    let fw_bary = max(fwidth(d_bary), 1.0e-5);

    if (in.style_flag & 0x80000000u) != 0u {
        discard;
    }

    if clip_on {
        let d = dot(in.world_pos - sci.plane_origin.xyz, sci.plane_normal.xyz);
        if d > 0.0 {
            discard;
        }
        // Crisp Amber (#FEC40B linear) rim right at the section cut contour
        if abs(d) < sci.range.w {
            return vec4<f32>(0.99, 0.55, 0.01, 1.0);
        }
    }

    // Compare A/B Wipe left side: Run A MatCap clay + 11-tap tangential Surface-LIC streamlines
    if wipe_on && in.clip_pos.x < f32(sci.flags.y) {
        var n = normalize(in.world_normal);
        if !front_facing {
            n = -n;
        }
        return vec4<f32>(matcap_clay_lic(n, in.world_pos, lic_on), 1.0);
    }

    // Cutaway hollow interior backface hatching (unmistakably marks solid interior)
    if !front_facing && cap_hatch {
        let stripe = step(0.55, fract((in.clip_pos.x + in.clip_pos.y) / 9.0));
        let c = mix(vec3<f32>(0.022, 0.024, 0.032), vec3<f32>(0.085, 0.092, 0.115), stripe);
        return vec4<f32>(c, 1.0);
    }

    // IEEE-754 NaN/Inf detection -> collision-free Oklab signal color
    if is_nan {
        return vec4<f32>(sci.nan_color.rgb, 1.0);
    }

    // Exact unlit lookup from 256x1 Rgba8UnormSrgb LUT (GPU decodes sRGB -> linear automatically,
    // and swapchain encodes linear -> sRGB identically for bit-exact legend parity!)
    var col = textureSampleLevel(lut_tex, lut_smp, vec2<f32>(t, 0.5), 0.0).rgb;

    // Optional thin anti-aliased iso-contour lines between discrete bands
    if show_iso && bands > 1.5 && !is_flat {
        let dist = abs(fract(q - 0.5) - 0.5);
        let line = 1.0 - smoothstep(0.0, fw_q * 1.15, dist);
        col = mix(col, col * 0.22, line * 0.65);
    }

    // Screen-space diagonal hatching for Out-Of-Range values (colorblind-safe!)
    if oor_hatch && (t_raw < -1.0e-4 || t_raw > 1.0001) {
        let h = step(0.62, fract((in.clip_pos.x + in.clip_pos.y) / 10.0));
        col = mix(col, vec3<f32>(0.90, 0.92, 0.96), h * 0.35);
    }

    // Barycentric anti-aliased cell wireframe overlay
    if wire_on {
        let wire_cov = 1.0 - smoothstep(0.0, fw_bary * 1.15, d_bary);
        col = mix(col, vec3<f32>(0.015, 0.02, 0.028), wire_cov * 0.68);
    }

    return vec4<f32>(col, 1.0);
}

// ============================================================================
// Filled Unlit Oklab Section Plane Slice
// ============================================================================
struct SliceIn {
    @location(0) pos: vec3<f32>,
    @location(1) scalar: f32,
    @location(2) uv: vec2<f32>,
};

struct SliceOut {
    @builtin(position) clip_pos: vec4<f32>,
    @location(0) scalar: f32,
    @location(1) uv: vec2<f32>,
};

@vertex
fn vs_slice(in: SliceIn) -> SliceOut {
    var out: SliceOut;
    out.clip_pos = frame.view_proj * vec4<f32>(in.pos, 1.0);
    out.scalar = in.scalar;
    out.uv = in.uv;
    return out;
}

@fragment
fn fs_slice(in: SliceOut) -> @location(0) vec4<f32> {
    let val = in.scalar;
    let is_nan = !(val == val) || abs(val) > 1.0e30;
    let safe_val = select(val, sci.range.x, is_nan);
    let log_scale = (sci.flags.x & 256u) != 0u;
    let t = clamp(norm_scalar(safe_val, sci.range.x, sci.range.y, log_scale), 0.0, 1.0);
    let bands = sci.range.z;
    let q = t * bands;
    let fw_q = max(fwidth(q), 1.0e-4);

    if in.uv.x < 0.018 || in.uv.x > 0.982 || in.uv.y < 0.018 || in.uv.y > 0.982 {
        return vec4<f32>(0.99, 0.55, 0.01, 1.0);
    }
    if is_nan {
        return vec4<f32>(sci.nan_color.rgb, 1.0);
    }

    var col = textureSampleLevel(lut_tex, lut_smp, vec2<f32>(t, 0.5), 0.0).rgb;
    if (sci.flags.x & 2u) != 0u && bands > 1.5 {
        let dist = abs(fract(q - 0.5) - 0.5);
        let line = 1.0 - smoothstep(0.0, fw_q * 1.15, dist);
        col = mix(col, col * 0.22, line * 0.65);
    }
    return vec4<f32>(col, 1.0);
}
