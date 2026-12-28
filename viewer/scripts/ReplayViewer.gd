extends Node3D

## rubble-bench v2.1.0 — Live Interactive & Snapshot Replay Viewer (Godot 4.8 Forward+)
## Zero physics in GDScript. Supports:
##   - Live TCP mode:   -- --live --port 9009
##   - Replay mode:     -- --series <dir_of_step_*.json>
##
## Strictly avoids %e/%g format specifiers and int/int division warnings.

const LiveClientScript = preload("res://scripts/LiveClient.gd")
const COLOR_MODES: Array[String] = ["Source / Role", "Velocity", "Spin |omega|", "Cluster"]

var _live_client: Node
var _is_live_mode: bool = false
var _live_host: String = "127.0.0.1"
var _live_port: int = 9009

# Replay mode state
var _series_files: Array[String] = []
var _series_idx: int = 0
var _series_playing: bool = true
var _series_accum: float = 0.0
var _series_fps: float = 24.0

# Current frame data (strictly read-only visual state)
var _scenario: String = "filled_impact"
var _step: int = 0
var _sim_time: float = 0.0
var _e_tot: float = 0.0
var _e_kin: float = 0.0
var _e_diss: float = 0.0
var _max_omega: float = 0.0
var _dL: float = 0.0
var _fragments: int = 0
var _m_lr_frac: float = 1.0
var _paused: bool = false
var _recording: bool = false
var _was_recording: bool = false
var _record_frames: int = 0
var _record_path: String = ""
var _positions: Array = []
var _velocities: Array = []
var _radii: Array = []
var _omegas: Array = []
var _groups: Array = []

# Rendering
var _multi_mesh_inst: MultiMeshInstance3D
var _multi_mesh: MultiMesh
var _trail_inst: MeshInstance3D
var _trail_mesh: ImmediateMesh
var _trail_history: Array = []
var _max_trail_len: int = 24
var _show_trails: bool = true
var _follow_core: bool = false
var _color_mode_idx: int = 0

# Camera orbit state
var _cam: Camera3D
var _cam_target: Vector3 = Vector3.ZERO
var _cam_yaw: float = 0.55
var _cam_pitch: float = 0.38
var _cam_dist: float = 5.4
var _dragging: bool = false
var _last_mouse: Vector2 = Vector2.ZERO

# UI references
var _status_label: Label
var _hud_label: Label
var _play_btn: Button
var _hint_label: Label
var _mu_slider: HSlider
var _mu_val: Label
var _cadh_slider: HSlider
var _cadh_val: Label
var _speed_slider: HSlider
var _speed_val: Label
var _connect_btn: Button
var _record_btn: Button

func _format_sci(val: float, digits: int = 2) -> String:
	if is_nan(val) or is_inf(val):
		return str(val)
	if abs(val) < 1e-30:
		return "0.00e+00"
	var sign_s: String = "-" if val < 0.0 else ""
	var av: float = abs(val)
	var exp_i: int = int(floor(log(av) / log(10.0)))
	var mant: float = av / pow(10.0, float(exp_i))
	if mant >= 10.0:
		mant *= 0.1
		exp_i += 1
	elif mant < 1.0:
		mant *= 10.0
		exp_i -= 1
	var exp_sign: String = "+" if exp_i >= 0 else "-"
	var exp_abs: int = abs(exp_i)
	var exp_s: String = ("%02d" % exp_abs)
	var fmt: String = "%." + str(digits) + "f"
	return sign_s + (fmt % mant) + "e" + exp_sign + exp_s

func _ready() -> void:
	_setup_environment()
	_setup_camera()
	_setup_multimesh()
	_setup_trails()
	_setup_ui()

	_live_client = LiveClientScript.new()
	add_child(_live_client)
	_live_client.frame_received.connect(_on_live_frame)
	_live_client.status_changed.connect(_on_live_status)

	_parse_cli_args()
	if _is_live_mode:
		_live_client.connect_to_server(_live_host, _live_port)
	elif not _series_files.is_empty():
		_load_series_frame(0)
	else:
		_hint_label.text = "Run: .\\start_live_sim.ps1  or  cargo run --release -- --live --port 9009"
		_hint_label.visible = true

func _parse_cli_args() -> void:
	var args: PackedStringArray = OS.get_cmdline_user_args()
	var i: int = 0
	while i < args.size():
		var a: String = args[i]
		if a == "--live":
			_is_live_mode = true
		elif a == "--port" and i + 1 < args.size():
			i += 1
			_live_port = int(args[i])
		elif a == "--host" and i + 1 < args.size():
			i += 1
			_live_host = args[i]
		elif a == "--series" and i + 1 < args.size():
			i += 1
			_load_series_dir(args[i])
		i += 1

func _load_series_dir(dir_path: String) -> void:
	_series_files.clear()
	var dir: DirAccess = DirAccess.open(dir_path)
	if dir == null:
		_on_live_status(false, "Series dir not found: " + dir_path)
		return
	var names: Array[String] = []
	dir.list_dir_begin()
	var fn: String = dir.get_next()
	while fn != "":
		if not dir.current_is_dir() and fn.ends_with(".json") and fn.begins_with("step_"):
			names.append(fn)
		fn = dir.get_next()
	dir.list_dir_end()
	names.sort()
	for name in names:
		_series_files.append(dir_path.path_join(name))
	_series_idx = 0
	if not _series_files.is_empty():
		_status_label.text = "REPLAY MODE (%d frames)" % _series_files.size()
		_status_label.add_theme_color_override("font_color", Color(0.35, 0.80, 1.0))

func _load_series_frame(idx: int) -> void:
	if _series_files.is_empty():
		return
	var clamped: int = clampi(idx, 0, _series_files.size() - 1)
	var f: FileAccess = FileAccess.open(_series_files[clamped], FileAccess.READ)
	if f == null:
		return
	var txt: String = f.get_as_text()
	f.close()
	var parsed: Variant = JSON.parse_string(txt)
	if typeof(parsed) != TYPE_DICTIONARY:
		return
	var d: Dictionary = parsed
	_scenario = "replay"
	_step = int(d.get("step", clamped))
	_sim_time = float(d.get("time_code", 0.0))
	var en: Dictionary = d.get("energy", {})
	_e_tot = float(en.get("total", 0.0))
	_e_kin = float(en.get("kinetic", 0.0))
	_positions = d.get("positions", [])
	_velocities = d.get("velocities", [])
	_radii = d.get("radii", [])
	_omegas = []
	_groups = []
	for k in range(_positions.size()):
		_omegas.append([0.0, 0.0, 0.0])
		_groups.append(0 if k < int(float(_positions.size()) * 0.5) else 1)
	_apply_frame_visuals()

func _setup_environment() -> void:
	var we: WorldEnvironment = WorldEnvironment.new()
	var env: Environment = Environment.new()
	env.background_mode = Environment.BG_COLOR
	env.background_color = Color(0.03, 0.04, 0.07)
	env.ambient_light_source = Environment.AMBIENT_SOURCE_COLOR
	env.ambient_light_color = Color(0.28, 0.34, 0.45)
	env.ambient_light_energy = 0.75
	env.glow_enabled = true
	env.glow_intensity = 0.55
	env.glow_bloom = 0.12
	we.environment = env
	add_child(we)

	var key_light: DirectionalLight3D = DirectionalLight3D.new()
	key_light.rotation_degrees = Vector3(-40.0, 35.0, 0.0)
	key_light.light_energy = 1.6
	key_light.light_color = Color(1.0, 0.96, 0.90)
	add_child(key_light)

	var fill_light: DirectionalLight3D = DirectionalLight3D.new()
	fill_light.rotation_degrees = Vector3(25.0, -145.0, 0.0)
	fill_light.light_energy = 0.55
	fill_light.light_color = Color(0.55, 0.75, 1.0)
	add_child(fill_light)

func _setup_camera() -> void:
	_cam = Camera3D.new()
	_cam.fov = 52.0
	_cam.near = 0.05
	_cam.far = 200.0
	add_child(_cam)
	_update_camera_transform()

func _update_camera_transform() -> void:
	var cp: float = cos(_cam_pitch)
	var offset: Vector3 = Vector3(
		_cam_dist * cp * sin(_cam_yaw),
		_cam_dist * sin(_cam_pitch),
		_cam_dist * cp * cos(_cam_yaw)
	)
	_cam.global_position = _cam_target + offset
	_cam.look_at(_cam_target, Vector3.UP)

func _setup_multimesh() -> void:
	var sphere: SphereMesh = SphereMesh.new()
	sphere.radius = 1.0
	sphere.height = 2.0
	sphere.radial_segments = 18
	sphere.rings = 10

	var mat: StandardMaterial3D = StandardMaterial3D.new()
	mat.vertex_color_use_as_albedo = true
	mat.roughness = 0.42
	mat.metallic = 0.12
	sphere.material = mat

	_multi_mesh = MultiMesh.new()
	_multi_mesh.transform_format = MultiMesh.TRANSFORM_3D
	_multi_mesh.use_colors = true
	_multi_mesh.instance_count = 0
	_multi_mesh.mesh = sphere

	_multi_mesh_inst = MultiMeshInstance3D.new()
	_multi_mesh_inst.multimesh = _multi_mesh
	add_child(_multi_mesh_inst)

func _setup_trails() -> void:
	_trail_mesh = ImmediateMesh.new()
	var mat: StandardMaterial3D = StandardMaterial3D.new()
	mat.shading_mode = BaseMaterial3D.SHADING_MODE_UNSHADED
	mat.vertex_color_use_as_albedo = true
	mat.transparency = BaseMaterial3D.TRANSPARENCY_ALPHA
	_trail_inst = MeshInstance3D.new()
	_trail_inst.mesh = _trail_mesh
	_trail_inst.material_override = mat
	add_child(_trail_inst)

func _setup_ui() -> void:
	var layer: CanvasLayer = CanvasLayer.new()
	add_child(layer)

	# Top-left HUD & status
	var hud_panel: PanelContainer = PanelContainer.new()
	hud_panel.position = Vector2(14.0, 14.0)
	layer.add_child(hud_panel)

	var hud_vbox: VBoxContainer = VBoxContainer.new()
	hud_vbox.add_theme_constant_override("separation", 4)
	hud_panel.add_child(hud_vbox)

	_status_label = Label.new()
	_status_label.text = "DISCONNECTED"
	_status_label.add_theme_color_override("font_color", Color(1.0, 0.42, 0.42))
	hud_vbox.add_child(_status_label)

	_hud_label = Label.new()
	_hud_label.text = "rubble-bench v2.1.0 Live Viewer"
	_hud_label.add_theme_font_size_override("font_size", 13)
	hud_vbox.add_child(_hud_label)

	_hint_label = Label.new()
	_hint_label.text = ""
	_hint_label.add_theme_font_size_override("font_size", 12)
	_hint_label.add_theme_color_override("font_color", Color(0.95, 0.80, 0.40))
	_hint_label.visible = false
	hud_vbox.add_child(_hint_label)

	# Right-side compact control panel
	var ctrl_panel: PanelContainer = PanelContainer.new()
	ctrl_panel.anchor_left = 1.0
	ctrl_panel.anchor_right = 1.0
	ctrl_panel.anchor_top = 0.0
	ctrl_panel.anchor_bottom = 0.0
	ctrl_panel.offset_left = -248.0
	ctrl_panel.offset_right = -14.0
	ctrl_panel.offset_top = 14.0
	ctrl_panel.custom_minimum_size = Vector2(234.0, 0.0)
	layer.add_child(ctrl_panel)

	var vb: VBoxContainer = VBoxContainer.new()
	vb.add_theme_constant_override("separation", 6)
	ctrl_panel.add_child(vb)

	var title_lbl: Label = Label.new()
	title_lbl.text = "Live Controls"
	title_lbl.add_theme_font_size_override("font_size", 14)
	vb.add_child(title_lbl)

	_connect_btn = Button.new()
	_connect_btn.text = "Connect Live (127.0.0.1:9009)"
	_connect_btn.pressed.connect(func() -> void:
		_is_live_mode = true
		_live_client.connect_to_server(_live_host, _live_port)
	)
	vb.add_child(_connect_btn)

	var scen_lbl: Label = Label.new()
	scen_lbl.text = "Scenario"
	scen_lbl.add_theme_font_size_override("font_size", 12)
	vb.add_child(scen_lbl)

	for pair in [
		["Filled Impact", "filled_impact"],
		["Tidal Disruption", "tidal_disruption"],
		["Accretion Disk", "accretion_disk"],
		["Binary Merger", "binary_merger"],
	]:
		var btn: Button = Button.new()
		btn.text = pair[0]
		var sc_id: String = pair[1]
		btn.pressed.connect(func() -> void:
			_trail_history.clear()
			if _live_client.is_live_connected():
				_live_client.send_command({"cmd": "reset", "scenario": sc_id})
		)
		vb.add_child(btn)

	var row_btns: HBoxContainer = HBoxContainer.new()
	row_btns.add_theme_constant_override("separation", 6)
	vb.add_child(row_btns)

	_play_btn = Button.new()
	_play_btn.text = "Pause"
	_play_btn.size_flags_horizontal = Control.SIZE_EXPAND_FILL
	_play_btn.pressed.connect(_toggle_pause)
	row_btns.add_child(_play_btn)

	var reset_btn: Button = Button.new()
	reset_btn.text = "Reset"
	reset_btn.size_flags_horizontal = Control.SIZE_EXPAND_FILL
	reset_btn.pressed.connect(func() -> void:
		_trail_history.clear()
		if _live_client.is_live_connected():
			_live_client.send_command({"cmd": "reset", "scenario": _scenario})
		elif not _series_files.is_empty():
			_series_idx = 0
			_load_series_frame(0)
	)
	row_btns.add_child(reset_btn)

	var imp_btn: Button = Button.new()
	imp_btn.text = "Launch Impactor"
	imp_btn.pressed.connect(func() -> void:
		if _live_client.is_live_connected():
			_live_client.send_command({"cmd": "spawn_impactor", "speed": 2.4})
	)
	vb.add_child(imp_btn)

	_record_btn = Button.new()
	_record_btn.text = "Record"
	_record_btn.pressed.connect(func() -> void:
		if _live_client.is_live_connected():
			if _recording:
				_live_client.send_command({"cmd": "stop_record"})
			else:
				_live_client.send_command({"cmd": "start_record"})
	)
	vb.add_child(_record_btn)

	# Friction slider
	var mu_row: HBoxContainer = HBoxContainer.new()
	vb.add_child(mu_row)
	var mu_name: Label = Label.new()
	mu_name.text = "Friction mu_s:"
	mu_name.size_flags_horizontal = Control.SIZE_EXPAND_FILL
	mu_name.add_theme_font_size_override("font_size", 12)
	mu_row.add_child(mu_name)
	_mu_val = Label.new()
	_mu_val.text = "0.50"
	_mu_val.add_theme_font_size_override("font_size", 12)
	mu_row.add_child(_mu_val)
	_mu_slider = HSlider.new()
	_mu_slider.min_value = 0.0
	_mu_slider.max_value = 1.5
	_mu_slider.step = 0.05
	_mu_slider.value = 0.50
	_mu_slider.value_changed.connect(func(v: float) -> void:
		_mu_val.text = "%.2f" % v
		_send_params()
	)
	vb.add_child(_mu_slider)

	# Cohesion slider
	var c_row: HBoxContainer = HBoxContainer.new()
	vb.add_child(c_row)
	var c_name: Label = Label.new()
	c_name.text = "Cohesion c_adh:"
	c_name.size_flags_horizontal = Control.SIZE_EXPAND_FILL
	c_name.add_theme_font_size_override("font_size", 12)
	c_row.add_child(c_name)
	_cadh_val = Label.new()
	_cadh_val.text = "0.015"
	_cadh_val.add_theme_font_size_override("font_size", 12)
	c_row.add_child(_cadh_val)
	_cadh_slider = HSlider.new()
	_cadh_slider.min_value = 0.0
	_cadh_slider.max_value = 0.15
	_cadh_slider.step = 0.005
	_cadh_slider.value = 0.015
	_cadh_slider.value_changed.connect(func(v: float) -> void:
		_cadh_val.text = "%.3f" % v
		_send_params()
	)
	vb.add_child(_cadh_slider)

	# Speed slider
	var s_row: HBoxContainer = HBoxContainer.new()
	vb.add_child(s_row)
	var s_name: Label = Label.new()
	s_name.text = "Speed (time_scale):"
	s_name.size_flags_horizontal = Control.SIZE_EXPAND_FILL
	s_name.add_theme_font_size_override("font_size", 12)
	s_row.add_child(s_name)
	_speed_val = Label.new()
	_speed_val.text = "1.0x"
	_speed_val.add_theme_font_size_override("font_size", 12)
	s_row.add_child(_speed_val)
	_speed_slider = HSlider.new()
	_speed_slider.min_value = 0.25
	_speed_slider.max_value = 4.0
	_speed_slider.step = 0.25
	_speed_slider.value = 1.0
	_speed_slider.value_changed.connect(func(v: float) -> void:
		_speed_val.text = "%.2fx" % v
		_send_params()
	)
	vb.add_child(_speed_slider)

	var keys_lbl: Label = Label.new()
	keys_lbl.text = "Drag: Orbit  Scroll: Zoom\nSpace: Play/Pause  C: Color\nT: Trails  F: Follow Core"
	keys_lbl.add_theme_font_size_override("font_size", 11)
	keys_lbl.add_theme_color_override("font_color", Color(0.68, 0.74, 0.85))
	vb.add_child(keys_lbl)

func _send_params() -> void:
	if _live_client != null and _live_client.is_live_connected():
		_live_client.send_command({
			"cmd": "set_params",
			"mu_s": _mu_slider.value,
			"c_adh": _cadh_slider.value,
			"time_scale": _speed_slider.value,
		})

func _toggle_pause() -> void:
	if _live_client.is_live_connected():
		_paused = not _paused
		_live_client.send_command({"cmd": "pause" if _paused else "resume"})
		_play_btn.text = "Play" if _paused else "Pause"
	elif not _series_files.is_empty():
		_series_playing = not _series_playing
		_play_btn.text = "Play" if not _series_playing else "Pause"

func _on_live_status(connected: bool, message: String) -> void:
	_status_label.text = message
	if connected:
		_status_label.add_theme_color_override("font_color", Color(0.32, 0.92, 0.48))
		_hint_label.visible = false
	else:
		_status_label.add_theme_color_override("font_color", Color(1.0, 0.42, 0.42))
		_hint_label.text = "Hint: .\\rust_core\\target\\release\\rubble_bench_core.exe --live --port %d" % _live_port
		_hint_label.visible = true

func _on_live_frame(frame: Dictionary) -> void:
	_scenario = str(frame.get("scenario", _scenario))
	_step = int(frame.get("step", 0))
	_sim_time = float(frame.get("t", 0.0))
	_e_tot = float(frame.get("e_tot", 0.0))
	_e_kin = float(frame.get("e_kin", 0.0))
	_e_diss = float(frame.get("e_diss", 0.0))
	_max_omega = float(frame.get("max_omega", 0.0))
	_dL = float(frame.get("dL", 0.0))
	_fragments = int(frame.get("fragments", 0))
	_m_lr_frac = float(frame.get("m_lr_frac", 1.0))
	_paused = bool(frame.get("paused", false))
	_play_btn.text = "Play" if _paused else "Pause"

	_was_recording = _recording
	_recording = bool(frame.get("recording", false))
	_record_frames = int(frame.get("record_frames", 0))
	_record_path = str(frame.get("record_path", _record_path))
	if _recording:
		_record_btn.text = "Stop Rec (%d)" % _record_frames
		_record_btn.add_theme_color_override("font_color", Color(1.0, 0.35, 0.35))
		_hint_label.text = "Recording -> %s" % _record_path
		_hint_label.visible = true
	else:
		_record_btn.text = "Record"
		_record_btn.remove_theme_color_override("font_color")
		if _was_recording and not _record_path.is_empty():
			_hint_label.text = "Saved %d frames -> %s" % [_record_frames, _record_path]
			_hint_label.visible = true

	_positions = frame.get("pos", [])
	_velocities = frame.get("vel", [])
	_radii = frame.get("rad", [])
	_omegas = frame.get("omega", [])
	_groups = frame.get("group", [])
	_apply_frame_visuals()

func _color_for_particle(i: int, grp: int) -> Color:
	if grp == 2:
		# Central star / planet accent
		return Color(1.0, 0.72, 0.25) if _scenario == "accretion_disk" else Color(0.38, 0.62, 0.95)
	if _color_mode_idx == 0:
		# Source / Role
		if grp == 0:
			return Color(0.28, 0.78, 1.0)
		elif grp == 1:
			return Color(0.98, 0.56, 0.24)
		elif grp == 3:
			return Color(0.96, 0.30, 0.58)
		return Color(0.85, 0.88, 0.92)
	elif _color_mode_idx == 1:
		# Velocity magnitude
		var spd: float = 0.0
		if i < _velocities.size():
			var v: Array = _velocities[i]
			spd = sqrt(float(v[0]) * float(v[0]) + float(v[1]) * float(v[1]) + float(v[2]) * float(v[2]))
		var t: float = clampf(spd / 3.0, 0.0, 1.0)
		return Color(0.15 + 0.85 * t, 0.85 - 0.55 * abs(t - 0.5) * 2.0, 1.0 - 0.85 * t)
	elif _color_mode_idx == 2:
		# Spin |omega|
		var wm: float = 0.0
		if i < _omegas.size():
			var w: Array = _omegas[i]
			wm = sqrt(float(w[0]) * float(w[0]) + float(w[1]) * float(w[1]) + float(w[2]) * float(w[2]))
		var t2: float = clampf(wm / 8.0, 0.0, 1.0)
		return Color(0.25 + 0.75 * t2, 0.30 + 0.60 * (1.0 - t2), 0.95 - 0.60 * t2)
	# Cluster / radial distance proxy
	var p: Array = _positions[i]
	var r: float = sqrt(float(p[0]) * float(p[0]) + float(p[1]) * float(p[1]) + float(p[2]) * float(p[2]))
	var tc: float = clampf(r / 3.5, 0.0, 1.0)
	return Color(0.20 + 0.75 * tc, 0.85 - 0.45 * tc, 0.95 - 0.70 * tc)

func _apply_frame_visuals() -> void:
	var n: int = _positions.size()
	if _multi_mesh.instance_count != n:
		_multi_mesh.instance_count = n
		_trail_history.clear()

	var com: Vector3 = Vector3.ZERO
	var cur_pts: Array = []
	for i in range(n):
		var p: Array = _positions[i]
		# Map sim (x, y, z) -> Godot (x, z, y) so orbital plane sits nicely horizontal
		var pos: Vector3 = Vector3(float(p[0]), float(p[2]), float(p[1]))
		var rad: float = float(_radii[i]) if i < _radii.size() else 0.08
		var grp: int = int(_groups[i]) if i < _groups.size() else 0
		var xform: Transform3D = Transform3D(Basis.IDENTITY.scaled(Vector3(rad, rad, rad)), pos)
		_multi_mesh.set_instance_transform(i, xform)
		_multi_mesh.set_instance_color(i, _color_for_particle(i, grp))
		com += pos
		cur_pts.append(pos)

	if n > 0 and _follow_core:
		_cam_target = _cam_target.lerp(com / float(n), 0.12)
		_update_camera_transform()

	# Update trails (sample up to 240 particles cleanly)
	if _show_trails and n > 0:
		_trail_history.append(cur_pts)
		if _trail_history.size() > _max_trail_len:
			_trail_history.pop_front()
		_rebuild_trails(n)
	else:
		_trail_mesh.clear_surfaces()

	var fps: int = int(Engine.get_frames_per_second())
	_hud_label.text = (
		"Scenario: %s   |   Color: %s\n" % [_scenario, COLOR_MODES[_color_mode_idx]]
		+ "N=%d   step=%d   t=%.3f   FPS=%d\n" % [n, _step, _sim_time, fps]
		+ "E_tot=%s   E_diss=%s\n" % [_format_sci(_e_tot, 2), _format_sci(_e_diss, 2)]
		+ "max|w|=%.2f   |dL|=%s\n" % [_max_omega, _format_sci(_dL, 1)]
		+ "Fragments: %d   |   M_lr: %.2f" % [_fragments, _m_lr_frac]
	)

func _rebuild_trails(n: int) -> void:
	_trail_mesh.clear_surfaces()
	var h_len: int = _trail_history.size()
	if h_len < 2:
		return
	_trail_mesh.surface_begin(Mesh.PRIMITIVE_LINES)
	var stride: int = 1 if n <= 120 else 2
	for i in range(0, n, stride):
		var grp: int = int(_groups[i]) if i < _groups.size() else 0
		if grp == 2:
			continue
		var base_c: Color = _color_for_particle(i, grp)
		for k in range(1, h_len):
			var prev_frame: Array = _trail_history[k - 1]
			var curr_frame: Array = _trail_history[k]
			if i >= prev_frame.size() or i >= curr_frame.size():
				continue
			var alpha: float = float(k) / float(h_len) * 0.42
			var c: Color = Color(base_c.r, base_c.g, base_c.b, alpha)
			_trail_mesh.surface_set_color(c)
			_trail_mesh.surface_add_vertex(prev_frame[i])
			_trail_mesh.surface_set_color(c)
			_trail_mesh.surface_add_vertex(curr_frame[i])
	_trail_mesh.surface_end()

func _process(delta: float) -> void:
	if not _is_live_mode and not _series_files.is_empty() and _series_playing:
		_series_accum += delta
		var step_dt: float = 1.0 / maxf(_series_fps, 1.0)
		if _series_accum >= step_dt:
			_series_accum -= step_dt
			_series_idx = (_series_idx + 1) % _series_files.size()
			_load_series_frame(_series_idx)

func _unhandled_input(event: InputEvent) -> void:
	if event is InputEventMouseButton:
		var mb: InputEventMouseButton = event
		if mb.button_index == MOUSE_BUTTON_LEFT:
			_dragging = mb.pressed
			_last_mouse = mb.position
		elif mb.button_index == MOUSE_BUTTON_WHEEL_UP and mb.pressed:
			_cam_dist = maxf(1.2, _cam_dist * 0.88)
			_update_camera_transform()
		elif mb.button_index == MOUSE_BUTTON_WHEEL_DOWN and mb.pressed:
			_cam_dist = minf(32.0, _cam_dist * 1.14)
			_update_camera_transform()
	elif event is InputEventMouseMotion and _dragging:
		var mm: InputEventMouseMotion = event
		var d: Vector2 = mm.position - _last_mouse
		_last_mouse = mm.position
		_cam_yaw -= d.x * 0.0065
		_cam_pitch = clampf(_cam_pitch + d.y * 0.0065, -1.45, 1.45)
		_update_camera_transform()
	elif event is InputEventKey and event.pressed and not event.echo:
		var ek: InputEventKey = event
		if ek.keycode == KEY_SPACE:
			_toggle_pause()
		elif ek.keycode == KEY_C:
			_color_mode_idx = (_color_mode_idx + 1) % COLOR_MODES.size()
			_apply_frame_visuals()
		elif ek.keycode == KEY_T:
			_show_trails = not _show_trails
			if not _show_trails:
				_trail_mesh.clear_surfaces()
		elif ek.keycode == KEY_F:
			_follow_core = not _follow_core
			if not _follow_core:
				_cam_target = Vector3.ZERO
				_update_camera_transform()
