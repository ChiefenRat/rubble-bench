use rubble_bench_core::snapshot::{to_json_f32, to_json_f64};
use rubble_bench_core::{
    cast_to_f32, plummer_16_f64, run_velocity_verlet_f32, run_velocity_verlet_f64,
};

const REQUIRED_KEYS: &[&str] = &[
    "\"schema_version\": \"1.0\"",
    "\"seed\":",
    "\"integrator\":",
    "\"precision\":",
    "\"dt\":",
    "\"softening_eps\":",
    "\"step\":",
    "\"time_code\":",
    "\"masses\":",
    "\"radii\":",
    "\"positions\":",
    "\"velocities\":",
    "\"energy\":",
    "\"kinetic\":",
    "\"potential\":",
    "\"total\":",
    "\"momentum\":",
    "\"angular_momentum\":",
];

#[test]
fn snapshot_f64_contains_required_keys_and_is_deterministic() {
    let mut a = plummer_16_f64(1337, 0.005, 0.05);
    let mut b = plummer_16_f64(1337, 0.005, 0.05);
    run_velocity_verlet_f64(&mut a, 10);
    run_velocity_verlet_f64(&mut b, 10);

    let ja = to_json_f64(&a).expect("f64 snapshot serialization failed");
    let jb = to_json_f64(&b).expect("f64 snapshot serialization failed");

    assert_eq!(ja, jb, "JSON output must be deterministic for identical states");
    for key in REQUIRED_KEYS {
        assert!(ja.contains(key), "missing required key fragment: {}", key);
    }
    assert!(ja.contains("\"precision\": \"fp64\""));
    assert!(!ja.contains("NaN") && !ja.contains("inf"));
    assert_eq!(a.masses.len(), 16);
    assert_eq!(a.radii.len(), 16);
    assert_eq!(a.positions.len(), 16);
    assert_eq!(a.velocities.len(), 16);
}

#[test]
fn snapshot_f32_contains_required_keys_and_rejects_mismatched_lengths() {
    let mut st = cast_to_f32(&plummer_16_f64(1337, 0.005, 0.05));
    run_velocity_verlet_f32(&mut st, 10);

    let json = to_json_f32(&st).expect("f32 snapshot serialization failed");
    for key in REQUIRED_KEYS {
        assert!(json.contains(key), "missing required key fragment: {}", key);
    }
    assert!(json.contains("\"precision\": \"fp32\""));
    assert!(!json.contains("NaN") && !json.contains("inf"));

    let mut bad = st.clone();
    bad.radii.pop();
    assert!(
        to_json_f32(&bad).is_err(),
        "serializer must reject mismatched array lengths"
    );
}
