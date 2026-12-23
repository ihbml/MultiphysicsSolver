// CFDSolver M1 Unified WGSL Shaders:
// - Pass 1: Studio vignette dark grey background (#24262D -> #15171C)
// - Pass 2: Endless Reverse-Z anti-aliased CAD grid
// - Pass 3: Vertex-pulling Surface shader (MatCap + Cavity, Fresnel X-Ray, Selection #004AFD)
// - Pass 4: Reverse-Z biased Crease & Open-Boundary warning edges (#EF233C)
// - Pass 5: R32Uint GPU 1-pixel patch picking pass

struct FrameUniforms {
    view_proj: mat4x4<f32>,
    inv_view_proj: mat4x4<f32>,
    view: mat4x4<f32>,
    camera_eye_rel: vec4<f32>, // xyz = eye relative to render origin, w = grid_pitch
    params: vec4<f32>,         // x = shading_mode (0=MatCap, 1=XRay, 2=Wireframe), y = edge_bias, z = show_open_warn, w = aspect
    selection: vec4<u32>,      // x = selected_patch + 1 (0=none), y = hovered_patch + 1 (0=none), z = 0, w = 0
};

@group(0) @binding(0)
var<uniform> frame: FrameUniforms;

// ============================================================================
// Pass 1: Studio Vignette Background
// ============================================================================
struct BgOut {
    @builtin(position) clip_pos: vec4<f32>,
    @location(0) uv: vec2<f32>,
};

@vertex
fn vs_bg(@builtin(vertex_index) vid: u32) -> BgOut {
    let x = f32(i32(vid & 1u) * 4 - 1);
    let y = f32(i32(vid >> 1u) * 4 - 1);
    var out: BgOut;
    out.clip_pos = vec4<f32>(x, y, 0.0, 1.0);
    out.uv = vec2<f32>(x * 0.5 + 0.5, 0.5 - y * 0.5);
    return out;
}

@fragment
fn fs_bg(in: BgOut) -> @location(0) vec4<f32> {
    let d = length((in.uv - vec2<f32>(0.5, 0.48)) * vec2<f32>(1.25, 1.0));
    // Neutral studio-vignette dark grey (#24262D center -> #15171C edges, linear space approx)
    let center = vec3<f32>(0.0185, 0.0202, 0.0265);
    let edge = vec3<f32>(0.0075, 0.0085, 0.0115);
    let col = mix(center, edge, smoothstep(0.05, 0.95, d));
    return vec4<f32>(col, 1.0);
}

// ============================================================================
// Pass 2: Endless Reverse-Z CAD Grid
// ============================================================================
struct GridOut {
    @builtin(position) clip_pos: vec4<f32>,
    @location(0) near_pt: vec3<f32>,
    @location(1) far_pt: vec3<f32>,
};

fn unproject(ndc_xy: vec2<f32>, ndc_z: f32) -> vec3<f32> {
    let h = frame.inv_view_proj * vec4<f32>(ndc_xy, ndc_z, 1.0);
    return h.xyz / h.w;
}

@vertex
fn vs_grid(@builtin(vertex_index) vid: u32) -> GridOut {
    let x = f32(i32(vid & 1u) * 4 - 1);
    let y = f32(i32(vid >> 1u) * 4 - 1);
    var out: GridOut;
    out.clip_pos = vec4<f32>(x, y, 0.5, 1.0);
    // Unproject near plane (z=1.0) and mid-frustum (z=0.5) to build an exact finite ray direction
    out.near_pt = unproject(vec2<f32>(x, y), 1.0);
    out.far_pt = unproject(vec2<f32>(x, y), 0.5);
    return out;
}

struct GridFragOut {
    @location(0) color: vec4<f32>,
    @builtin(frag_depth) depth: f32,
};

fn grid_mask(coord: vec2<f32>, inv_pitch: f32) -> f32 {
    let p = coord * inv_pitch;
    let deriv = max(fwidth(p), vec2<f32>(1e-5));
    let cell = abs(fract(p - 0.5) - 0.5) / deriv;
    return 1.0 - min(min(cell.x, cell.y), 1.0);
}

@fragment
fn fs_grid(in: GridOut) -> GridFragOut {
    let ray_dir = normalize(in.far_pt - in.near_pt);
    let denom = ray_dir.y;
    let safe_denom = select(denom, 1e-6, abs(denom) < 1e-6);
    let grid_y = frame.params.w; // floor plane y relative to render origin
    let t_hit = (grid_y - in.near_pt.y) / safe_denom;
    let wp = in.near_pt + ray_dir * max(t_hit, 0.0);
    let coord = wp.xz;

    let pitch = max(frame.camera_eye_rel.w, 1e-5);
    let minor = grid_mask(coord, 1.0 / pitch);
    let major = grid_mask(coord, 0.2 / pitch);
    let fw_c = max(fwidth(coord), vec2<f32>(1e-5));
    let axis_x = 1.0 - min(abs(coord.y) / (fw_c.y * 1.4), 1.0);
    let axis_z = 1.0 - min(abs(coord.x) / (fw_c.x * 1.4), 1.0);

    let cam_dist = max(length(frame.camera_eye_rel.xyz), pitch);
    let max_rad = cam_dist * 4.5;
    if abs(denom) < 1e-5 || t_hit <= 0.0 || length(coord) > max_rad {
        discard;
    }

    let radial_fade = 1.0 - smoothstep(max_rad * 0.25, max_rad, length(coord));
    let grazing_fade = smoothstep(0.02, 0.16, abs(ray_dir.y));

    var col = vec3<f32>(0.08, 0.09, 0.12) * minor;
    col = mix(col, vec3<f32>(0.18, 0.21, 0.28), major * 0.9);
    var alpha = max(minor * 0.26, major * 0.50);

    if axis_x > 0.01 {
        col = mix(col, vec3<f32>(0.65, 0.10, 0.10), axis_x);
        alpha = max(alpha, axis_x * 0.65);
    }
    if axis_z > 0.01 {
        col = mix(col, vec3<f32>(0.10, 0.28, 0.72), axis_z);
        alpha = max(alpha, axis_z * 0.65);
    }

    alpha *= radial_fade * grazing_fade;
    if alpha < 0.004 {
        discard;
    }

    let clip = frame.view_proj * vec4<f32>(wp, 1.0);
    var out: GridFragOut;
    out.color = vec4<f32>(col, alpha);
    out.depth = clamp(clip.z / clip.w, 0.0, 1.0);
    return out;
}

// ============================================================================
// Pass 3 & Pass 5: Vertex-Pulling Surface & R32Uint GPU Picking
// ============================================================================
@group(1) @binding(0) var<storage, read> positions: array<vec4<f32>>;
@group(1) @binding(1) var<storage, read> normals: array<vec4<f32>>;
@group(1) @binding(2) var<storage, read> indices: array<u32>;
@group(1) @binding(3) var<storage, read> tri_group: array<u32>;
@group(1) @binding(4) var<storage, read> face_style: array<u32>;

struct SurfOut {
    @builtin(position) clip_pos: vec4<f32>,
    @location(0) world_pos: vec3<f32>,
    @location(1) world_normal: vec3<f32>,
    @location(2) @interpolate(flat) face_group: u32,
    @location(3) @interpolate(flat) style_flag: u32,
};

@vertex
fn vs_surface(@builtin(vertex_index) vid: u32) -> SurfOut {
    let tri_id = vid / 3u;
    let v_idx = indices[vid];
    let pos = positions[v_idx].xyz;
    let nrm = normals[v_idx].xyz;

    var out: SurfOut;
    out.world_pos = pos;
    out.world_normal = nrm;
    out.clip_pos = frame.view_proj * vec4<f32>(pos, 1.0);
    out.face_group = tri_group[tri_id];
    out.style_flag = face_style[tri_id];
    return out;
}

fn matcap_cad_clay(n_world: vec3<f32>, v_dir: vec3<f32>, dn: f32) -> vec3<f32> {
    let nv = normalize((frame.view * vec4<f32>(n_world, 0.0)).xyz);
    let u = nv.x * 0.5 + 0.5;
    let v = nv.y * 0.5 + 0.5;
    let r = clamp(length(nv.xy), 0.0, 1.0);

    // High-contrast silvery CAD studio clay MatCap (linear space)
    let shadow_col = vec3<f32>(0.048, 0.054, 0.068);
    let mid_col = vec3<f32>(0.24, 0.265, 0.305);
    let lit_col = vec3<f32>(0.54, 0.575, 0.635);
    let base_grad = mix(
        mix(shadow_col, mid_col, smoothstep(0.06, 0.52, v)),
        lit_col,
        smoothstep(0.46, 0.94, v),
    );
    let key_strip = smoothstep(0.66, 0.84, v) * smoothstep(0.0, 0.62, 1.0 - abs(u - 0.42) * 1.65) * 0.32;
    let key_dir = normalize(vec3<f32>(-0.38, 0.62, 0.68));
    let key_spec = pow(max(dot(nv, key_dir), 0.0), 18.0) * 0.26;
    let fill_dir = normalize(vec3<f32>(0.72, -0.18, 0.66));
    let fill_bounce = pow(max(dot(nv, fill_dir), 0.0), 3.0) * 0.09;
    let cavity_rim = pow(r, 3.2) * 0.16;
    let ndv = clamp(abs(dot(n_world, v_dir)), 0.0, 1.0);
    let silhouette = (1.0 - smoothstep(0.0, 0.30, ndv)) * 0.09;
    let cavity = 1.0 - clamp((dn - 0.04) * 0.45, 0.0, 0.26);

    let shade = base_grad
        + vec3<f32>(key_strip + key_spec + cavity_rim)
        + vec3<f32>(0.85, 0.92, 1.0) * fill_bounce
        - vec3<f32>(silhouette);
    return max(shade * cavity, vec3<f32>(0.015));
}

@fragment
fn fs_surface(in: SurfOut, @builtin(front_facing) front_facing: bool) -> @location(0) vec4<f32> {
    var n = normalize(in.world_normal);
    // Compute derivative in uniform control flow before discarding hidden patches.
    let dn = length(fwidth(n));
    if (in.style_flag & 0x80000000u) != 0u {
        discard;
    }
    if !front_facing {
        n = -n;
    }
    let v = normalize(frame.camera_eye_rel.xyz - in.world_pos);
    let mode = u32(round(frame.params.x));

    var col = matcap_cad_clay(n, v, dn);
    var alpha = 1.0;

    if mode == 1u {
        // Uniform low-alpha X-Ray glass body + crisp narrow silhouette rim (no confusing alpha gradient!)
        let ndv = clamp(abs(dot(n, v)), 0.0, 1.0);
        let rim = smoothstep(0.72, 0.97, 1.0 - ndv);
        let base_tint = vec3<f32>(0.28, 0.33, 0.41);
        let rim_tint = vec3<f32>(0.80, 0.88, 0.98);
        col = mix(base_tint, rim_tint, rim);
        alpha = clamp(0.14 + rim * 0.56, 0.14, 0.70);
    } else if mode == 2u {
        // Subtle dark base under wireframe
        col = vec3<f32>(0.03, 0.035, 0.045);
    }

    // FaceStyle SSBO rules (conflict red #EF233C > rule match #004AFD > hover #FEC40B)
    let fresnel_sel = pow(1.0 - clamp(abs(dot(n, v)), 0.0, 1.0), 2.2);
    let style = in.style_flag & 0x7fffffffu;
    if style == 2u {
        let crimson = vec3<f32>(0.86, 0.018, 0.045); // linear #EF233C overlap conflict
        col = mix(col, crimson, 0.48 + 0.36 * fresnel_sel);
        alpha = max(alpha, 0.68);
    } else if style == 1u || frame.selection.x == (in.face_group + 1u) {
        let eblue = vec3<f32>(0.0, 0.068, 0.985); // linear #004AFD
        col = mix(col, eblue, 0.34 + 0.42 * fresnel_sel);
        if mode == 1u {
            alpha = max(alpha, 0.34 + 0.38 * fresnel_sel);
        }
    } else if frame.selection.y == (in.face_group + 1u) {
        let amber = vec3<f32>(0.99, 0.55, 0.01); // linear #FEC40B
        col = mix(col, amber, 0.22 + 0.30 * fresnel_sel);
    }

    return vec4<f32>(col, alpha);
}

@fragment
fn fs_pick(in: SurfOut) -> @location(0) u32 {
    if (in.style_flag & 0x80000000u) != 0u {
        discard;
    }
    return in.face_group + 1u;
}

// ============================================================================
// Pass 4: Topological Crease & Open-Boundary Warning Edges
// ============================================================================
struct EdgeIn {
    @location(0) pos: vec3<f32>,
    @location(1) kind: u32,
};

struct EdgeOut {
    @builtin(position) clip_pos: vec4<f32>,
    @location(0) @interpolate(flat) kind: u32,
};

@vertex
fn vs_edges(in: EdgeIn) -> EdgeOut {
    var out: EdgeOut;
    var clip = frame.view_proj * vec4<f32>(in.pos, 1.0);
    // Scale-invariant multiplicative Reverse-Z pull eliminates Z-fighting at all zoom levels
    clip.z *= 1.0012;
    out.clip_pos = clip;
    out.kind = in.kind;
    return out;
}

@fragment
fn fs_edges(in: EdgeOut) -> @location(0) vec4<f32> {
    if in.kind == 1u {
        if frame.params.z < 0.5 {
            discard;
        }
        // Crimson warning (#EF233C linear) for open/non-watertight boundary edges
        return vec4<f32>(0.86, 0.018, 0.045, 0.96);
    }
    let mode = u32(round(frame.params.x));
    if mode == 2u {
        return vec4<f32>(0.32, 0.46, 0.65, 0.92);
    }
    return vec4<f32>(0.012, 0.015, 0.022, 0.82);
}
