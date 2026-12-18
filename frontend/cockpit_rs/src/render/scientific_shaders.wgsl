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
    flags: vec4<u32>,        // x = bitmask (1=flat_cell, 2=iso_lines, 4=oor_hatch, 8=clip, 16=cap_hatch)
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
    @location(1) smooth_val: f32,
    @location(2) @interpolate(flat) flat_val: f32,
};

@vertex
fn vs_sci(@builtin(vertex_index) vid: u32) -> SciOut {
    let tri_id = vid / 3u;
    let v_idx = indices[vid];
    let pos = positions[v_idx].xyz;

    var out: SciOut;
    out.world_pos = pos;
    out.clip_pos = frame.view_proj * vec4<f32>(pos, 1.0);
    out.smooth_val = vert_scalar[v_idx];
    out.flat_val = cell_scalar[tri_id];
    return out;
}

@fragment
fn fs_sci(in: SciOut, @builtin(front_facing) front_facing: bool) -> @location(0) vec4<f32> {
    let mask = sci.flags.x;
    let is_flat = (mask & 1u) != 0u;
    let show_iso = (mask & 2u) != 0u;
    let oor_hatch = (mask & 4u) != 0u;
    let clip_on = (mask & 8u) != 0u;
    let cap_hatch = (mask & 16u) != 0u;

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

    // Cutaway hollow interior backface hatching (unmistakably marks solid interior)
    if !front_facing && cap_hatch {
        let stripe = step(0.55, fract((in.clip_pos.x + in.clip_pos.y) / 9.0));
        let c = mix(vec3<f32>(0.022, 0.024, 0.032), vec3<f32>(0.085, 0.092, 0.115), stripe);
        return vec4<f32>(c, 1.0);
    }

    let val = select(in.smooth_val, in.flat_val, is_flat);
    // IEEE-754 NaN/Inf detection -> collision-free Oklab signal color
    if !(val == val) || abs(val) > 1.0e30 {
        return vec4<f32>(sci.nan_color.rgb, 1.0);
    }

    let span = max(sci.range.y - sci.range.x, 1.0e-12);
    let t_raw = (val - sci.range.x) / span;
    let t = clamp(t_raw, 0.0, 1.0);

    // Exact unlit lookup from 256x1 Rgba8UnormSrgb LUT (GPU decodes sRGB -> linear automatically,
    // and swapchain encodes linear -> sRGB identically for bit-exact legend parity!)
    var col = textureSampleLevel(lut_tex, lut_smp, vec2<f32>(t, 0.5), 0.0).rgb;

    // Optional thin anti-aliased iso-contour lines between discrete bands
    let bands = sci.range.z;
    if show_iso && bands > 1.5 && !is_flat {
        let q = t * bands;
        let fw = max(fwidth(q), 1.0e-4);
        let dist = abs(fract(q - 0.5) - 0.5);
        let line = 1.0 - smoothstep(0.0, fw * 1.15, dist);
        col = mix(col, col * 0.22, line * 0.65);
    }

    // Screen-space diagonal hatching for Out-Of-Range values (colorblind-safe!)
    if oor_hatch && (t_raw < -1.0e-4 || t_raw > 1.0001) {
        let h = step(0.62, fract((in.clip_pos.x + in.clip_pos.y) / 10.0));
        col = mix(col, vec3<f32>(0.90, 0.92, 0.96), h * 0.35);
    }

    return vec4<f32>(col, 1.0);
}
