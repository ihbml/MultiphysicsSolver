// CFDSolver M2 Previz WGSL Shaders:
// - Pass A: Internal semantic X-Ray volumes (Fluid cooling channels #004AFD, CHT core #FEC40B)
// - Pass B: GPU-instanced 3D flow & heat-flux arrows on BC patches and MRF zones
// - Pass C: Colored 3D domain & physics actor gizmo wireframes

struct FrameUniforms {
    view_proj: mat4x4<f32>,
    inv_view_proj: mat4x4<f32>,
    view: mat4x4<f32>,
    camera_eye_rel: vec4<f32>,
    params: vec4<f32>,
    selection: vec4<u32>,
};

@group(0) @binding(0)
var<uniform> frame: FrameUniforms;

// ============================================================================
// Pass A: Internal Semantic X-Ray Volumes
// ============================================================================
struct VolIn {
    @location(0) pos: vec3<f32>,
    @location(1) normal: vec3<f32>,
    @location(2) color: vec4<f32>,
};

struct VolOut {
    @builtin(position) clip_pos: vec4<f32>,
    @location(0) world_pos: vec3<f32>,
    @location(1) world_normal: vec3<f32>,
    @location(2) color: vec4<f32>,
};

@vertex
fn vs_vol(in: VolIn) -> VolOut {
    var out: VolOut;
    out.world_pos = in.pos;
    out.world_normal = in.normal;
    out.color = in.color;
    out.clip_pos = frame.view_proj * vec4<f32>(in.pos, 1.0);
    return out;
}

@fragment
fn fs_vol(in: VolOut, @builtin(front_facing) front_facing: bool) -> @location(0) vec4<f32> {
    var n = normalize(in.world_normal);
    if !front_facing {
        n = -n;
    }
    let v = normalize(frame.camera_eye_rel.xyz - in.world_pos);
    let ndv = clamp(abs(dot(n, v)), 0.0, 1.0);
    let fresnel = pow(1.0 - ndv, 1.8);

    // Soft internal glow with brighter silhouette rims (matches target_physics_xray_graph.jpg)
    let rim_lift = mix(0.62, 1.45, fresnel);
    let col = in.color.rgb * rim_lift + vec3<f32>(0.18, 0.24, 0.30) * fresnel * in.color.rgb;
    let alpha = clamp(in.color.a * (0.42 + 0.58 * fresnel), 0.14, 0.88);
    return vec4<f32>(col, alpha);
}

// ============================================================================
// Pass B: GPU-Instanced 3D Flow & Heat-Flux Arrows
// ============================================================================
struct ArrowVertIn {
    @location(0) local_pos: vec3<f32>,
    @location(1) local_normal: vec3<f32>,
};

struct ArrowInstIn {
    @location(2) origin: vec3<f32>,
    @location(3) scale: f32,
    @location(4) dir: vec3<f32>,
    @location(5) color: vec4<f32>,
};

struct ArrowOut {
    @builtin(position) clip_pos: vec4<f32>,
    @location(0) world_normal: vec3<f32>,
    @location(1) color: vec4<f32>,
};

fn build_basis(fwd_in: vec3<f32>) -> mat3x3<f32> {
    let f = normalize(fwd_in);
    let up_ref = select(vec3<f32>(0.0, 1.0, 0.0), vec3<f32>(1.0, 0.0, 0.0), abs(f.y) > 0.92);
    let r = normalize(cross(up_ref, f));
    let u = cross(f, r);
    return mat3x3<f32>(r, u, f);
}

@vertex
fn vs_arrow(vert: ArrowVertIn, inst: ArrowInstIn) -> ArrowOut {
    let basis = build_basis(inst.dir);
    let world_pos = inst.origin + basis * (vert.local_pos * inst.scale);
    let world_n = normalize(basis * vert.local_normal);

    var out: ArrowOut;
    out.clip_pos = frame.view_proj * vec4<f32>(world_pos, 1.0);
    out.world_normal = world_n;
    out.color = inst.color;
    return out;
}

@fragment
fn fs_arrow(in: ArrowOut) -> @location(0) vec4<f32> {
    let nv = normalize((frame.view * vec4<f32>(in.world_normal, 0.0)).xyz);
    let l1 = normalize(vec3<f32>(0.4, 0.65, 0.7));
    let l2 = normalize(vec3<f32>(-0.5, -0.25, 0.4));
    let diff = 0.42 + 0.58 * max(dot(nv, l1), 0.0) + 0.22 * max(dot(nv, l2), 0.0);
    return vec4<f32>(in.color.rgb * diff, in.color.a);
}

// ============================================================================
// Pass C: Colored 3D Domain & Physics Actor Gizmo Wireframes
// ============================================================================
struct GizmoIn {
    @location(0) pos: vec3<f32>,
    @location(1) color: vec4<f32>,
};

struct GizmoOut {
    @builtin(position) clip_pos: vec4<f32>,
    @location(0) color: vec4<f32>,
};

@vertex
fn vs_gizmo(in: GizmoIn) -> GizmoOut {
    var out: GizmoOut;
    var clip = frame.view_proj * vec4<f32>(in.pos, 1.0);
    // Scale-invariant multiplicative Reverse-Z pull so gizmo lines stay crisp over coincident planes
    clip.z *= 1.0015;
    out.clip_pos = clip;
    out.color = in.color;
    return out;
}

@fragment
fn fs_gizmo(in: GizmoOut) -> @location(0) vec4<f32> {
    return in.color;
}
