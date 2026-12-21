// CFDSolver 3D Post-Processing Visualization WGSL Shaders:
// - Pass 1: Translucent glass/LUT Marching-Tetrahedra isosurfaces (`vs_iso` / `fs_iso`)
// - Pass 2: Scale-invariant front-to-back 3D volumetric raymarching (`vs_vol` / `fs_vol`)
// - Pass 3: Crossed-ribbon RK4 streamlines with travelling comet pulses (`vs_stream` / `fs_stream`)
// - Pass 4: Extra multi-plane slices P2 & P3 with Cyan/Violet borders (`vs_extra_slice` / `fs_extra_slice`)
// - Pass 5: Optional volume domain wireframe bounds (`vs_wire` / `fs_wire`)

struct FrameUniforms {
    view_proj: mat4x4<f32>,
    inv_view_proj: mat4x4<f32>,
    view: mat4x4<f32>,
    camera_eye_rel: vec4<f32>, // xyz = eye relative to render origin, w = grid_pitch
    params: vec4<f32>,         // x = shading_mode, y = edge_bias, z = show_open_warn, w = floor_y
    selection: vec4<u32>,      // x = selected_patch + 1, y = hovered_patch + 1, z = 0, w = 0
};

struct PostVizUniforms {
    vol_min: vec4<f32>,        // xyz = box min rel, w = density_scale
    vol_max: vec4<f32>,        // xyz = box max rel, w = gamma
    vol_params: vec4<f32>,     // x = threshold_low, y = threshold_high, z = step_count, w = preset_id (0..3)
    iso_ranges_0: vec4<f32>,   // x = layer0 min, y = layer0 max, z = opacity, w = lit_shading (0/1)
    iso_ranges_1: vec4<f32>,   // x = layer1 min, y = layer1 max, z = opacity, w = lit_shading (0/1)
    iso_ranges_2: vec4<f32>,   // x = layer2 min, y = layer2 max, z = opacity, w = lit_shading (0/1)
    iso_tint_0: vec4<f32>,     // xyz = tint linear rgb, w = use_solid_tint (0/1)
    iso_tint_1: vec4<f32>,
    iso_tint_2: vec4<f32>,
    stream_params: vec4<f32>,  // x = field_min, y = field_max, z = time_s, w = pulse_speed
    flags: vec4<u32>,          // x = bitmask (1=clip_on, 2=animate_pulses, 4=show_iso_lines, 8=log_scale), y = bands
    plane_origin: vec4<f32>,   // xyz = clip plane P1 origin rel, w = active_field min_val
    plane_normal: vec4<f32>,   // xyz = clip plane P1 unit normal, w = active_field max_val
};

@group(0) @binding(0) var<uniform> frame: FrameUniforms;

@group(1) @binding(0) var<uniform> pv: PostVizUniforms;
@group(1) @binding(1) var lut_tex: texture_2d<f32>;
@group(1) @binding(2) var lut_smp: sampler;
@group(1) @binding(3) var vol_tex: texture_3d<f32>;
@group(1) @binding(4) var vol_smp: sampler;

fn norm_scalar(val: f32, lo: f32, hi: f32, log_on: bool) -> f32 {
    let lin = (val - lo) / max(hi - lo, 1.0e-12);
    let lo_safe = max(lo, 1.0e-6);
    let l_lo = log(lo_safe);
    let l_hi = log(max(hi, lo_safe + 1.0e-6));
    let lg = (log(max(val, 1.0e-6)) - l_lo) / max(l_hi - l_lo, 1.0e-6);
    return select(lin, lg, log_on && lo >= 0.0);
}

fn sample_lut(t: f32) -> vec3<f32> {
    return textureSampleLevel(lut_tex, lut_smp, vec2<f32>(clamp(t, 0.0, 1.0), 0.5), 0.0).rgb;
}

// ============================================================================
// Pass 1: Marching-Tetrahedra Isosurface Shells
// ============================================================================
struct IsoIn {
    @location(0) pos: vec3<f32>,
    @location(1) normal: vec3<f32>,
    @location(2) scalar: f32,
    @location(3) layer_idx: u32,
};

struct IsoOut {
    @builtin(position) clip_pos: vec4<f32>,
    @location(0) world_pos: vec3<f32>,
    @location(1) world_normal: vec3<f32>,
    @location(2) scalar: f32,
    @location(3) @interpolate(flat) layer_idx: u32,
};

@vertex
fn vs_iso(in: IsoIn) -> IsoOut {
    var out: IsoOut;
    out.world_pos = in.pos;
    out.world_normal = in.normal;
    out.scalar = in.scalar;
    out.layer_idx = in.layer_idx;
    out.clip_pos = frame.view_proj * vec4<f32>(in.pos, 1.0);
    return out;
}

@fragment
fn fs_iso(in: IsoOut, @builtin(front_facing) front_facing: bool) -> @location(0) vec4<f32> {
    let mask = pv.flags.x;
    let clip_on = (mask & 1u) != 0u;
    let log_scale = (mask & 8u) != 0u;

    if clip_on && dot(in.world_pos - pv.plane_origin.xyz, pv.plane_normal.xyz) > 0.0 {
        discard;
    }

    var ranges = pv.iso_ranges_0;
    var tint = pv.iso_tint_0;
    if in.layer_idx == 1u {
        ranges = pv.iso_ranges_1;
        tint = pv.iso_tint_1;
    } else if in.layer_idx == 2u {
        ranges = pv.iso_ranges_2;
        tint = pv.iso_tint_2;
    }

    let t = clamp(norm_scalar(in.scalar, ranges.x, ranges.y, log_scale), 0.0, 1.0);
    let lut_col = sample_lut(t);
    let base_col = mix(lut_col, tint.xyz, step(0.5, tint.w));

    if ranges.w <= 0.5 {
        return vec4<f32>(base_col, clamp(ranges.z, 0.04, 1.0));
    }

    var n = normalize(in.world_normal);
    if !front_facing {
        n = -n;
    }
    let view_vec = frame.camera_eye_rel.xyz - in.world_pos;
    let v = view_vec / max(length(view_vec), 1.0e-6);
    let l_key = normalize(vec3<f32>(0.55, 0.78, 0.42));
    let key_diff = 0.22 + 0.78 * max(dot(n, l_key), 0.0);
    let hemi = mix(vec3<f32>(0.16, 0.19, 0.25), vec3<f32>(0.50, 0.53, 0.58), n.y * 0.5 + 0.5);
    let h_vec = l_key + v;
    let h = h_vec / max(length(h_vec), 1.0e-6);
    let spec = pow(max(dot(n, h), 0.0), 42.0) * 0.36;
    let ndv = clamp(abs(dot(n, v)), 0.0, 1.0);
    let fresnel = pow(1.0 - ndv, 3.0);

    let lit_col = base_col * (hemi + vec3<f32>(0.86, 0.85, 0.82) * key_diff)
        + vec3<f32>(0.90, 0.94, 1.0) * (spec + fresnel * 0.48);
    let alpha = clamp(ranges.z + fresnel * 0.32 * (1.0 - ranges.z * 0.5), 0.05, 0.96);
    return vec4<f32>(lit_col, alpha);
}

// ============================================================================
// Pass 2: Volumetric Raymarching (Premultiplied Alpha Output)
// ============================================================================
struct VolBoxIn {
    @location(0) unit_pos: vec3<f32>,
};

struct VolBoxOut {
    @builtin(position) clip_pos: vec4<f32>,
    @location(0) world_pos: vec3<f32>,
};

@vertex
fn vs_vol(in: VolBoxIn) -> VolBoxOut {
    let wp = mix(pv.vol_min.xyz, pv.vol_max.xyz, in.unit_pos);
    var out: VolBoxOut;
    out.world_pos = wp;
    out.clip_pos = frame.view_proj * vec4<f32>(wp, 1.0);
    return out;
}

@fragment
fn fs_vol(in: VolBoxOut) -> @location(0) vec4<f32> {
    let bmin = pv.vol_min.xyz;
    let bmax = pv.vol_max.xyz;
    let bspan = max(bmax - bmin, vec3<f32>(1.0e-6));
    let ro = frame.camera_eye_rel.xyz;
    let ray_raw = in.world_pos - ro;
    let rd = ray_raw / max(length(ray_raw), 1.0e-6);
    let safe_rd = select(rd, vec3<f32>(1.0e-6), abs(rd) < vec3<f32>(1.0e-6));
    let inv_rd = 1.0 / safe_rd;

    let t0 = (bmin - ro) * inv_rd;
    let t1 = (bmax - ro) * inv_rd;
    let tmin_v = min(t0, t1);
    let tmax_v = max(t0, t1);
    let t_enter = max(max(max(tmin_v.x, tmin_v.y), tmin_v.z), 0.0);
    let t_exit = min(min(tmax_v.x, tmax_v.y), tmax_v.z);
    if t_exit <= t_enter {
        discard;
    }

    let steps = clamp(i32(pv.vol_params.z + 0.5), 16, 64);
    let dt = (t_exit - t_enter) / f32(steps);
    let diag = max(length(bspan), 1.0e-4);
    let step_ds = dt / diag;
    let jitter = fract(sin(dot(in.clip_pos.xy, vec2<f32>(12.9898, 78.233))) * 43758.5453);

    let lo = pv.vol_params.x;
    let hi = max(pv.vol_params.y, lo + 1.0e-3);
    let preset_id = i32(pv.vol_params.w + 0.5);
    let density_scale = max(pv.vol_min.w, 0.0);
    let gamma = max(pv.vol_max.w, 0.2);
    let clip_on = (pv.flags.x & 1u) != 0u;

    var acc_rgb = vec3<f32>(0.0);
    var acc_a = 0.0;
    for (var i: i32 = 0; i < steps; i = i + 1) {
        let t = t_enter + (f32(i) + jitter) * dt;
        let p = ro + rd * t;
        if clip_on && dot(p - pv.plane_origin.xyz, pv.plane_normal.xyz) > 0.0 {
            continue;
        }
        let uvw = clamp((p - bmin) / bspan, vec3<f32>(0.0), vec3<f32>(1.0));
        let texel = textureSampleLevel(vol_tex, vol_smp, uvw, 0.0);
        let s = texel.r;
        let grad = texel.g;
        let mask_b = texel.b;
        let s_gate = smoothstep(lo, hi, s);

        var dens = 0.0;
        if preset_id == 0 {
            // ThermalPlume: vivid hot top + subtle gradient boost
            dens = pow(s_gate, gamma) * (0.45 + 1.65 * s_gate + 0.55 * grad);
        } else if preset_id == 1 {
            // WakeCloud: soft mid-range density envelope
            let bell = sin(clamp(s_gate, 0.0, 1.0) * 3.14159265);
            dens = pow(0.35 * s_gate + 0.65 * bell, gamma) * (0.85 + 0.45 * grad);
        } else if preset_id == 2 {
            // VortexCore: sharp high threshold + strong gradient boost
            dens = pow(s_gate, gamma * 1.35) * (0.35 + 2.20 * grad);
        } else {
            // FullField: gentle uniform fog
            dens = pow(s_gate, gamma) * (0.55 + 0.25 * grad);
        }

        let sigma = dens * mask_b * density_scale * step_ds * 4.8;
        let sample_a = 1.0 - exp(-max(sigma, 0.0));
        let rgb = sample_lut(s) * (0.95 + 0.80 * s);
        acc_rgb = acc_rgb + (1.0 - acc_a) * rgb * sample_a;
        acc_a = acc_a + (1.0 - acc_a) * sample_a;
        if acc_a > 0.985 {
            break;
        }
    }

    if acc_a < 1.0e-3 {
        discard;
    }
    return vec4<f32>(acc_rgb, acc_a);
}

// ============================================================================
// Pass 3: Crossed-Ribbon RK4 Streamlines with Travelling Comet Pulses
// ============================================================================
struct StreamIn {
    @location(0) pos: vec3<f32>,
    @location(1) normal: vec3<f32>,
    @location(2) scalar: f32,
    @location(3) arc_s: f32,
    @location(4) speed_norm: f32,
    @location(5) line_phase: f32,
};

struct StreamOut {
    @builtin(position) clip_pos: vec4<f32>,
    @location(0) world_normal: vec3<f32>,
    @location(1) scalar: f32,
    @location(2) arc_s: f32,
    @location(3) speed_norm: f32,
    @location(4) line_phase: f32,
};

@vertex
fn vs_stream(in: StreamIn) -> StreamOut {
    var out: StreamOut;
    out.clip_pos = frame.view_proj * vec4<f32>(in.pos, 1.0);
    out.world_normal = in.normal;
    out.scalar = in.scalar;
    out.arc_s = in.arc_s;
    out.speed_norm = in.speed_norm;
    out.line_phase = in.line_phase;
    return out;
}

@fragment
fn fs_stream(in: StreamOut) -> @location(0) vec4<f32> {
    let mask = pv.flags.x;
    let animate_pulses = (mask & 2u) != 0u;
    let log_scale = (mask & 8u) != 0u;

    let t = clamp(norm_scalar(in.scalar, pv.stream_params.x, pv.stream_params.y, log_scale), 0.0, 1.0);
    var col = sample_lut(t);
    let n = normalize(in.world_normal);
    let l_key = normalize(vec3<f32>(0.55, 0.78, 0.42));
    let shade = 0.42 + 0.58 * abs(dot(n, l_key));
    col = col * shade;

    if animate_pulses {
        let diag = max(length(pv.vol_max.xyz - pv.vol_min.xyz), 1.0e-4);
        let freq = 2.8 / diag;
        let phase = fract(
            in.arc_s * freq
            - pv.stream_params.z * pv.stream_params.w * (0.45 + 0.9 * in.speed_norm)
            + in.line_phase
        );
        let pulse = pow(smoothstep(0.60, 0.99, phase), 2.1);
        col = col * (0.50 + 1.55 * pulse) + vec3<f32>(0.55, 0.76, 0.98) * pulse * 1.45;
    }

    return vec4<f32>(col, 0.96);
}

// ============================================================================
// Pass 4: Extra Multi-Plane Slices P2 (Cyan) & P3 (Violet)
// ============================================================================
struct ExtraSliceIn {
    @location(0) pos: vec3<f32>,
    @location(1) scalar: f32,
    @location(2) uv: vec2<f32>,
    @location(3) opacity: f32,
    @location(4) flags_f: f32,
};

struct ExtraSliceOut {
    @builtin(position) clip_pos: vec4<f32>,
    @location(0) scalar: f32,
    @location(1) uv: vec2<f32>,
    @location(2) opacity: f32,
    @location(3) @interpolate(flat) flags_f: f32,
};

@vertex
fn vs_extra_slice(in: ExtraSliceIn) -> ExtraSliceOut {
    var out: ExtraSliceOut;
    out.clip_pos = frame.view_proj * vec4<f32>(in.pos, 1.0);
    out.scalar = in.scalar;
    out.uv = in.uv;
    out.opacity = in.opacity;
    out.flags_f = in.flags_f;
    return out;
}

@fragment
fn fs_extra_slice(in: ExtraSliceOut) -> @location(0) vec4<f32> {
    let mask = pv.flags.x;
    let global_iso = (mask & 4u) != 0u;
    let log_scale = (mask & 8u) != 0u;
    let bands = f32(max(pv.flags.y, 1u));

    let lo = pv.plane_origin.w;
    let hi = pv.plane_normal.w;
    let t = clamp(norm_scalar(in.scalar, lo, hi, log_scale), 0.0, 1.0);
    let q = t * bands;
    let fw_q = max(fwidth(q), 1.0e-4);

    let code = i32(in.flags_f + 0.5);
    let plane_idx = code / 2;
    let plane_iso = (code % 2) != 0;

    if in.uv.x < 0.018 || in.uv.x > 0.982 || in.uv.y < 0.018 || in.uv.y > 0.982 {
        // P2 -> Cyan (#00D4FF linear), P3 -> Violet (#A855F7 linear)
        let rim_col = select(vec3<f32>(0.39, 0.09, 0.93), vec3<f32>(0.0, 0.66, 1.0), plane_idx == 1);
        return vec4<f32>(rim_col, clamp(in.opacity + 0.18, 0.55, 1.0));
    }

    var col = sample_lut(t);
    if global_iso && plane_iso && bands > 1.5 {
        let dist = abs(fract(q - 0.5) - 0.5);
        let line = 1.0 - smoothstep(0.0, fw_q * 1.15, dist);
        col = mix(col, col * 0.22, line * 0.65);
    }
    return vec4<f32>(col, clamp(in.opacity, 0.08, 1.0));
}

// ============================================================================
// Pass 5: Volume Domain Bounds Wireframe
// ============================================================================
@vertex
fn vs_wire(in: VolBoxIn) -> @builtin(position) vec4<f32> {
    let wp = mix(pv.vol_min.xyz, pv.vol_max.xyz, in.unit_pos);
    return frame.view_proj * vec4<f32>(wp, 1.0);
}

@fragment
fn fs_wire() -> @location(0) vec4<f32> {
    return vec4<f32>(0.24, 0.42, 0.62, 0.34);
}
