//! Zero-dependency JSON serializer for Snapshot Schema v1.0.
//!
//! Uses full IEEE-754 round-trip precision formatting:
//!   - `{:.17e}` for `f64`
//!   - `{:.9e}`  for `f32`

use std::fmt::Write as FmtWrite;
use std::fs;
use std::path::Path;

use crate::{compute_conserved_f32, compute_conserved_f64, State32, State64};

pub const SCHEMA_VERSION: &str = "1.0";

fn escape_json_string(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for ch in s.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => {
                let _ = write!(out, "\\u{:04x}", c as u32);
            }
            c => out.push(c),
        }
    }
    out
}

fn fmt_f64(val: f64, label: &str) -> Result<String, String> {
    if !val.is_finite() {
        return Err(format!("Non-finite f64 value in '{}': {}", label, val));
    }
    let normalized = if val == 0.0 { 0.0_f64 } else { val };
    Ok(format!("{:.17e}", normalized))
}

fn fmt_f32(val: f32, label: &str) -> Result<String, String> {
    if !val.is_finite() {
        return Err(format!("Non-finite f32 value in '{}': {}", label, val));
    }
    let normalized = if val == 0.0 { 0.0_f32 } else { val };
    Ok(format!("{:.9e}", normalized))
}

fn fmt_vec3_f64(v: &[f64; 3], label: &str) -> Result<String, String> {
    let a = fmt_f64(v[0], label)?;
    let b = fmt_f64(v[1], label)?;
    let c = fmt_f64(v[2], label)?;
    Ok(format!("[{}, {}, {}]", a, b, c))
}

fn fmt_vec3_f32(v: &[f32; 3], label: &str) -> Result<String, String> {
    let a = fmt_f32(v[0], label)?;
    let b = fmt_f32(v[1], label)?;
    let c = fmt_f32(v[2], label)?;
    Ok(format!("[{}, {}, {}]", a, b, c))
}

fn fmt_scalar_list_f64(vals: &[f64], label: &str) -> Result<String, String> {
    let mut parts = Vec::with_capacity(vals.len());
    for &v in vals {
        parts.push(fmt_f64(v, label)?);
    }
    Ok(format!("[{}]", parts.join(", ")))
}

fn fmt_scalar_list_f32(vals: &[f32], label: &str) -> Result<String, String> {
    let mut parts = Vec::with_capacity(vals.len());
    for &v in vals {
        parts.push(fmt_f32(v, label)?);
    }
    Ok(format!("[{}]", parts.join(", ")))
}

fn fmt_vec_list_f64(vals: &[[f64; 3]], label: &str) -> Result<String, String> {
    let mut out = String::from("[\n");
    for (i, v) in vals.iter().enumerate() {
        let comma = if i + 1 < vals.len() { "," } else { "" };
        let _ = writeln!(out, "    {}{}", fmt_vec3_f64(v, label)?, comma);
    }
    out.push_str("  ]");
    Ok(out)
}

fn fmt_vec_list_f32(vals: &[[f32; 3]], label: &str) -> Result<String, String> {
    let mut out = String::from("[\n");
    for (i, v) in vals.iter().enumerate() {
        let comma = if i + 1 < vals.len() { "," } else { "" };
        let _ = writeln!(out, "    {}{}", fmt_vec3_f32(v, label)?, comma);
    }
    out.push_str("  ]");
    Ok(out)
}

/// Serialize a double-precision state into Snapshot Schema v1.0 JSON.
pub fn to_json_f64(state: &State64) -> Result<String, String> {
    let n = state.masses.len();
    if n == 0 {
        return Err(String::from("Cannot serialize empty snapshot (N = 0)."));
    }
    if state.radii.len() != n || state.positions.len() != n || state.velocities.len() != n {
        return Err(format!(
            "Mismatched array lengths: masses={}, radii={}, positions={}, velocities={}",
            n,
            state.radii.len(),
            state.positions.len(),
            state.velocities.len()
        ));
    }

    let (energy, momentum, angular_momentum) = compute_conserved_f64(state);
    let mut out = String::with_capacity(1024);
    out.push_str("{\n");
    let _ = writeln!(out, "  \"schema_version\": \"{}\",", SCHEMA_VERSION);
    let _ = writeln!(out, "  \"seed\": {},", state.seed);
    let _ = writeln!(
        out,
        "  \"integrator\": \"{}\",",
        escape_json_string(&state.integrator)
    );
    let _ = writeln!(out, "  \"precision\": \"fp64\",");
    let _ = writeln!(out, "  \"dt\": {},", fmt_f64(state.dt, "dt")?);
    let _ = writeln!(
        out,
        "  \"softening_eps\": {},",
        fmt_f64(state.softening_eps, "softening_eps")?
    );
    let _ = writeln!(out, "  \"step\": {},", state.step);
    let _ = writeln!(
        out,
        "  \"time_code\": {},",
        fmt_f64(state.time_code, "time_code")?
    );
    let _ = writeln!(
        out,
        "  \"masses\": {},",
        fmt_scalar_list_f64(&state.masses, "masses")?
    );
    let _ = writeln!(
        out,
        "  \"radii\": {},",
        fmt_scalar_list_f64(&state.radii, "radii")?
    );
    let _ = writeln!(
        out,
        "  \"positions\": {},",
        fmt_vec_list_f64(&state.positions, "positions")?
    );
    let _ = writeln!(
        out,
        "  \"velocities\": {},",
        fmt_vec_list_f64(&state.velocities, "velocities")?
    );
    out.push_str("  \"energy\": {\n");
    let _ = writeln!(
        out,
        "    \"kinetic\": {},",
        fmt_f64(energy.kinetic, "energy.kinetic")?
    );
    let _ = writeln!(
        out,
        "    \"potential\": {},",
        fmt_f64(energy.potential, "energy.potential")?
    );
    let _ = writeln!(
        out,
        "    \"total\": {}",
        fmt_f64(energy.total, "energy.total")?
    );
    out.push_str("  },\n");
    let _ = writeln!(
        out,
        "  \"momentum\": {},",
        fmt_vec3_f64(&momentum, "momentum")?
    );
    let _ = writeln!(
        out,
        "  \"angular_momentum\": {}",
        fmt_vec3_f64(&angular_momentum, "angular_momentum")?
    );
    out.push_str("}\n");
    Ok(out)
}

/// Serialize a single-precision state into Snapshot Schema v1.0 JSON.
pub fn to_json_f32(state: &State32) -> Result<String, String> {
    let n = state.masses.len();
    if n == 0 {
        return Err(String::from("Cannot serialize empty snapshot (N = 0)."));
    }
    if state.radii.len() != n || state.positions.len() != n || state.velocities.len() != n {
        return Err(format!(
            "Mismatched array lengths: masses={}, radii={}, positions={}, velocities={}",
            n,
            state.radii.len(),
            state.positions.len(),
            state.velocities.len()
        ));
    }

    let (energy, momentum, angular_momentum) = compute_conserved_f32(state);
    let mut out = String::with_capacity(1024);
    out.push_str("{\n");
    let _ = writeln!(out, "  \"schema_version\": \"{}\",", SCHEMA_VERSION);
    let _ = writeln!(out, "  \"seed\": {},", state.seed);
    let _ = writeln!(
        out,
        "  \"integrator\": \"{}\",",
        escape_json_string(&state.integrator)
    );
    let _ = writeln!(out, "  \"precision\": \"fp32\",");
    let _ = writeln!(out, "  \"dt\": {},", fmt_f32(state.dt, "dt")?);
    let _ = writeln!(
        out,
        "  \"softening_eps\": {},",
        fmt_f32(state.softening_eps, "softening_eps")?
    );
    let _ = writeln!(out, "  \"step\": {},", state.step);
    let _ = writeln!(
        out,
        "  \"time_code\": {},",
        fmt_f64(state.time_code, "time_code")?
    );
    let _ = writeln!(
        out,
        "  \"masses\": {},",
        fmt_scalar_list_f32(&state.masses, "masses")?
    );
    let _ = writeln!(
        out,
        "  \"radii\": {},",
        fmt_scalar_list_f32(&state.radii, "radii")?
    );
    let _ = writeln!(
        out,
        "  \"positions\": {},",
        fmt_vec_list_f32(&state.positions, "positions")?
    );
    let _ = writeln!(
        out,
        "  \"velocities\": {},",
        fmt_vec_list_f32(&state.velocities, "velocities")?
    );
    out.push_str("  \"energy\": {\n");
    let _ = writeln!(
        out,
        "    \"kinetic\": {},",
        fmt_f64(energy.kinetic, "energy.kinetic")?
    );
    let _ = writeln!(
        out,
        "    \"potential\": {},",
        fmt_f64(energy.potential, "energy.potential")?
    );
    let _ = writeln!(
        out,
        "    \"total\": {}",
        fmt_f64(energy.total, "energy.total")?
    );
    out.push_str("  },\n");
    let _ = writeln!(
        out,
        "  \"momentum\": {},",
        fmt_vec3_f64(&momentum, "momentum")?
    );
    let _ = writeln!(
        out,
        "  \"angular_momentum\": {}",
        fmt_vec3_f64(&angular_momentum, "angular_momentum")?
    );
    out.push_str("}\n");
    Ok(out)
}

/// Write a Snapshot Schema v1.0 JSON string to disk, creating parent directories if needed.
pub fn write_json_file(path: &Path, json: &str) -> Result<(), String> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)
                .map_err(|e| format!("Failed to create directory '{}': {}", parent.display(), e))?;
        }
    }
    fs::write(path, json).map_err(|e| format!("Failed to write '{}': {}", path.display(), e))
}
