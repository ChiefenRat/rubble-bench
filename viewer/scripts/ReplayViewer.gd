extends Node3D
## rubble-bench Replay Viewer v0.5.1
## 100% dumb Snapshot Schema v1.0 JSON replay viewer.
## ZERO physics: no force integration, no collision detection, no state mutation.

enum ColorMode {
	CLUMP_HALF = 0,
	SPEED = 1,
}

const DEFAULT_FALLBACK_REL_PATH := "res://../runs/series_demo"
const BASE_PLAYBACK_FPS := 12.0
const MIN_RADIUS := 0.001

# Camera defaults
var _cam_target := Vector3.ZERO
var _cam_yaw := 0.65
var _cam_pitch := 0.42
var _cam_distance := 12.0

var _default_cam_target := Vector3.ZERO
var _default_cam_yaw := 0.65
var _default_cam_pitch := 0.42
var _default_cam_distance := 12.0

var _orbiting := false
var _panning := false

# Playback state
var _frame_paths: PackedStringArray = PackedStringArray()
var _frame_cache: Dictionary = {}
var _current_frame_idx := 0
var _is_playing := false
var _loop_enabled := true
var _playback_speed := 1.0
var _playback_accum := 0.0
var _color_mode: int = ColorMode.CLUMP_HALF
var _visual_radius_scale := 1.0
var _current_series_dir := ""
var _current_snapshot: Dictionary = {}
var _updating_scrubber := false

# 3D scene nodes
var _camera: Camera3D
var _sun: DirectionalLight3D
var _fill_light: DirectionalLight3D
var _world_env: WorldEnvironment
var _axes_root: Node3D
var _particles_mmi: MultiMeshInstance3D
var _particles_mm: MultiMesh

# HUD nodes
var _hud_layer: CanvasLayer
var _path_edit: LineEdit
var _load_button: Button
var _status_label: Label

var _play_button: Button
var _prev_button: Button
var _next_button: Button
var _loop_check: CheckButton
var _scrubber: HSlider
var _speed_option: OptionButton
var _color_button: Button
var _scale_slider: HSlider
var _scale_value_label: Label
var _telemetry_label: RichTextLabel


func _ready() -> void:
	_setup_3d_scene()
	_setup_hud()
	_update_camera_transform()

	var initial_dir := _resolve_initial_series_dir()
	_path_edit.text = initial_dir
	load_series(initial_dir)


func _process(delta: float) -> void:
	if not _is_playing or _frame_paths.is_empty():
		return

	var step_interval := 1.0 / (BASE_PLAYBACK_FPS * maxf(_playback_speed, 0.05))
	_playback_accum += delta

	if _playback_accum < step_interval:
		return

	var steps_to_advance := int(floor(_playback_accum / step_interval))
	_playback_accum -= float(steps_to_advance) * step_interval

	var next_idx := _current_frame_idx + steps_to_advance
	var last_idx := _frame_paths.size() - 1

	if next_idx > last_idx:
		if _loop_enabled:
			next_idx = next_idx % _frame_paths.size()
		else:
			next_idx = last_idx
			_set_playing(false)

	_show_frame(next_idx)


func _unhandled_input(event: InputEvent) -> void:
	# Keyboard shortcuts (ignored while typing inside the folder path LineEdit)
	if event is InputEventKey and event.pressed and not event.echo:
		if _path_edit != null and _path_edit.has_focus():
			return

		var key_event := event as InputEventKey
		match key_event.keycode:
			KEY_SPACE:
				_toggle_play()
				get_viewport().set_input_as_handled()
			KEY_LEFT:
				_step_frame(-1)
				get_viewport().set_input_as_handled()
			KEY_RIGHT:
				_step_frame(1)
				get_viewport().set_input_as_handled()
			KEY_R:
				_reset_camera()
				get_viewport().set_input_as_handled()
			KEY_ESCAPE:
				if _path_edit != null:
					_path_edit.release_focus()
		return

	# Mouse camera controls
	if event is InputEventMouseButton:
		var mb := event as InputEventMouseButton
		if mb.button_index == MOUSE_BUTTON_RIGHT or mb.button_index == MOUSE_BUTTON_LEFT:
			_orbiting = mb.pressed
			get_viewport().set_input_as_handled()
		elif mb.button_index == MOUSE_BUTTON_MIDDLE:
			_panning = mb.pressed
			get_viewport().set_input_as_handled()
		elif mb.button_index == MOUSE_BUTTON_WHEEL_UP and mb.pressed:
			_cam_distance = maxf(0.15, _cam_distance * 0.88)
			_update_camera_transform()
			get_viewport().set_input_as_handled()
		elif mb.button_index == MOUSE_BUTTON_WHEEL_DOWN and mb.pressed:
			_cam_distance = minf(100000.0, _cam_distance * 1.14)
			_update_camera_transform()
			get_viewport().set_input_as_handled()
		return

	if event is InputEventMouseMotion:
		var mm := event as InputEventMouseMotion
		if _orbiting:
			_cam_yaw -= mm.relative.x * 0.007
			_cam_pitch = clampf(_cam_pitch + mm.relative.y * 0.007, -1.52, 1.52)
			_update_camera_transform()
			get_viewport().set_input_as_handled()
		elif _panning:
			var pan_scale := _cam_distance * 0.0014
			var right := _camera.global_transform.basis.x
			var up := _camera.global_transform.basis.y
			_cam_target -= right * mm.relative.x * pan_scale
			_cam_target += up * mm.relative.y * pan_scale
			_update_camera_transform()
			get_viewport().set_input_as_handled()


# ------------------------------------------------------------------------------
# 3D Scene Setup
# ------------------------------------------------------------------------------

func _setup_3d_scene() -> void:
	# Dark neutral studio environment
	_world_env = WorldEnvironment.new()
	_world_env.name = "WorldEnvironment"
	var env := Environment.new()
	env.background_mode = Environment.BG_COLOR
	env.background_color = Color(0.055, 0.068, 0.095, 1.0)
	env.ambient_light_source = Environment.AMBIENT_SOURCE_COLOR
	env.ambient_light_color = Color(0.55, 0.62, 0.72, 1.0)
	env.ambient_light_energy = 0.65
	env.tonemap_mode = Environment.TONE_MAPPER_ACES
	_world_env.environment = env
	add_child(_world_env)

	# Key + fill lighting
	_sun = DirectionalLight3D.new()
	_sun.name = "KeyLight"
	_sun.rotation_degrees = Vector3(-42.0, 36.0, 0.0)
	_sun.light_energy = 1.35
	_sun.light_color = Color(1.0, 0.98, 0.95, 1.0)
	add_child(_sun)

	_fill_light = DirectionalLight3D.new()
	_fill_light.name = "FillLight"
	_fill_light.rotation_degrees = Vector3(32.0, -145.0, 0.0)
	_fill_light.light_energy = 0.45
	_fill_light.light_color = Color(0.68, 0.78, 1.0, 1.0)
	add_child(_fill_light)

	# Orbit camera
	_camera = Camera3D.new()
	_camera.name = "OrbitCamera"
	_camera.fov = 52.0
	_camera.near = 0.01
	_camera.far = 200000.0
	add_child(_camera)

	# Subtle origin axes (X red, Y green, Z blue)
	_axes_root = _build_origin_axes(2.0, 0.012)
	add_child(_axes_root)

	# MultiMesh particles renderer
	_particles_mmi = MultiMeshInstance3D.new()
	_particles_mmi.name = "ParticlesMultiMesh"

	var sphere := SphereMesh.new()
	sphere.radius = 1.0
	sphere.height = 2.0
	sphere.radial_segments = 16
	sphere.rings = 10

	var mat := StandardMaterial3D.new()
	mat.vertex_color_use_as_albedo = true
	mat.roughness = 0.48
	mat.metallic = 0.08
	sphere.material = mat

	_particles_mm = MultiMesh.new()
	_particles_mm.transform_format = MultiMesh.TRANSFORM_3D
	_particles_mm.use_colors = true
	_particles_mm.mesh = sphere
	_particles_mm.instance_count = 0

	_particles_mmi.multimesh = _particles_mm
	add_child(_particles_mmi)


func _build_origin_axes(axis_length: float, thickness: float) -> Node3D:
	var root := Node3D.new()
	root.name = "OriginAxes"

	var specs: Array = [
		{"name": "AxisX", "size": Vector3(axis_length, thickness, thickness), "offset": Vector3(axis_length * 0.5, 0.0, 0.0), "color": Color(0.92, 0.28, 0.28, 0.78)},
		{"name": "AxisY", "size": Vector3(thickness, axis_length, thickness), "offset": Vector3(0.0, axis_length * 0.5, 0.0), "color": Color(0.28, 0.88, 0.36, 0.78)},
		{"name": "AxisZ", "size": Vector3(thickness, thickness, axis_length), "offset": Vector3(0.0, 0.0, axis_length * 0.5), "color": Color(0.30, 0.55, 0.96, 0.78)},
	]

	for spec_var in specs:
		var spec := spec_var as Dictionary
		var mesh := BoxMesh.new()
		mesh.size = spec["size"] as Vector3

		var mat := StandardMaterial3D.new()
		mat.shading_mode = BaseMaterial3D.SHADING_MODE_UNSHADED
		mat.transparency = BaseMaterial3D.TRANSPARENCY_ALPHA
		mat.albedo_color = spec["color"] as Color
		mesh.material = mat

		var mi := MeshInstance3D.new()
		mi.name = str(spec["name"])
		mi.mesh = mesh
		mi.position = spec["offset"] as Vector3
		root.add_child(mi)

	# Tiny neutral origin marker
	var origin_mesh := SphereMesh.new()
	origin_mesh.radius = thickness * 2.2
	origin_mesh.height = thickness * 4.4
	var origin_mat := StandardMaterial3D.new()
	origin_mat.shading_mode = BaseMaterial3D.SHADING_MODE_UNSHADED
	origin_mat.albedo_color = Color(0.92, 0.94, 0.98, 0.9)
	origin_mesh.material = origin_mat
	var origin_mi := MeshInstance3D.new()
	origin_mi.name = "OriginDot"
	origin_mi.mesh = origin_mesh
	root.add_child(origin_mi)

	return root


func _update_camera_transform() -> void:
	if _camera == null:
		return

	var cos_pitch := cos(_cam_pitch)
	var offset := Vector3(
		sin(_cam_yaw) * cos_pitch,
		sin(_cam_pitch),
		cos(_cam_yaw) * cos_pitch
	) * _cam_distance

	_camera.global_position = _cam_target + offset
	_camera.look_at(_cam_target, Vector3.UP)


func _reset_camera() -> void:
	_cam_target = _default_cam_target
	_cam_yaw = _default_cam_yaw
	_cam_pitch = _default_cam_pitch
	_cam_distance = _default_cam_distance
	_update_camera_transform()


func _fit_camera_to_snapshot(snapshot: Dictionary) -> void:
	var positions_var: Variant = snapshot.get("positions", [])
	var radii_var: Variant = snapshot.get("radii", [])
	if not (positions_var is Array):
		return

	var positions := positions_var as Array
	if positions.is_empty():
		return

	var min_v := Vector3(INF, INF, INF)
	var max_v := Vector3(-INF, -INF, -INF)
	var radii: Array = radii_var as Array if radii_var is Array else []
	var valid_count := 0

	for i in range(positions.size()):
		var p := _to_vec3(positions[i])
		var r := _to_float(radii[i], 0.0) if i < radii.size() else 0.0
		min_v.x = minf(min_v.x, p.x - r)
		min_v.y = minf(min_v.y, p.y - r)
		min_v.z = minf(min_v.z, p.z - r)
		max_v.x = maxf(max_v.x, p.x + r)
		max_v.y = maxf(max_v.y, p.y + r)
		max_v.z = maxf(max_v.z, p.z + r)
		valid_count += 1

	if valid_count == 0:
		return

	var center := (min_v + max_v) * 0.5
	var extent := max_v - min_v
	var radius := maxf(extent.length() * 0.5, 1.0)

	_default_cam_target = center
	_default_cam_yaw = 0.65
	_default_cam_pitch = 0.42
	_default_cam_distance = clampf(radius * 2.6, 2.5, 50000.0)
	_reset_camera()

	# Rescale subtle origin axes relative to scene size so they stay legible
	var axis_scale := clampf(radius * 0.55, 0.5, 500.0)
	if _axes_root != null:
		_axes_root.scale = Vector3.ONE * (axis_scale / 2.0)


# ------------------------------------------------------------------------------
# HUD Setup
# ------------------------------------------------------------------------------

func _setup_hud() -> void:
	_hud_layer = CanvasLayer.new()
	_hud_layer.name = "HUDLayer"
	add_child(_hud_layer)

	var root_ui := Control.new()
	root_ui.name = "HUDRoot"
	root_ui.set_anchors_preset(Control.PRESET_FULL_RECT)
	root_ui.mouse_filter = Control.MOUSE_FILTER_IGNORE
	_hud_layer.add_child(root_ui)

	var panel_style := _make_panel_style()

	# Top bar: Series folder loader + status message
	var top_panel := PanelContainer.new()
	top_panel.name = "TopBar"
	top_panel.add_theme_stylebox_override("panel", panel_style)
	top_panel.mouse_filter = Control.MOUSE_FILTER_STOP
	top_panel.anchor_left = 0.0
	top_panel.anchor_right = 1.0
	top_panel.offset_left = 12.0
	top_panel.offset_top = 12.0
	top_panel.offset_right = -12.0
	root_ui.add_child(top_panel)

	var top_vbox := VBoxContainer.new()
	top_vbox.add_theme_constant_override("separation", 4)
	top_panel.add_child(top_vbox)

	var top_row := HBoxContainer.new()
	top_row.add_theme_constant_override("separation", 8)
	top_vbox.add_child(top_row)

	var path_label := Label.new()
	path_label.text = "Series:"
	top_row.add_child(path_label)

	_path_edit = LineEdit.new()
	_path_edit.placeholder_text = "C:\\rubble-bench\\runs\\series_demo"
	_path_edit.size_flags_horizontal = Control.SIZE_EXPAND_FILL
	_path_edit.text_submitted.connect(_on_path_submitted)
	top_row.add_child(_path_edit)

	_load_button = Button.new()
	_load_button.text = "Load"
	_load_button.pressed.connect(_on_load_pressed)
	top_row.add_child(_load_button)

	_color_button = Button.new()
	_color_button.text = "Color: Clump"
	_color_button.tooltip_text = "Toggle coloring between Clump Half and Speed |v|"
	_color_button.pressed.connect(_on_color_mode_pressed)
	top_row.add_child(_color_button)

	_status_label = Label.new()
	_status_label.text = "Ready."
	_status_label.add_theme_color_override("font_color", Color(0.80, 0.87, 0.96, 1.0))
	_status_label.add_theme_font_size_override("font_size", 12)
	_status_label.autowrap_mode = TextServer.AUTOWRAP_WORD_SMART
	top_vbox.add_child(_status_label)

	# Left read-only telemetry panel
	var telemetry_panel := PanelContainer.new()
	telemetry_panel.name = "TelemetryPanel"
	telemetry_panel.add_theme_stylebox_override("panel", panel_style)
	telemetry_panel.mouse_filter = Control.MOUSE_FILTER_STOP
	telemetry_panel.offset_left = 12.0
	telemetry_panel.offset_top = 86.0
	telemetry_panel.custom_minimum_size = Vector2(280.0, 0.0)
	root_ui.add_child(telemetry_panel)

	var tel_vbox := VBoxContainer.new()
	tel_vbox.add_theme_constant_override("separation", 6)
	telemetry_panel.add_child(tel_vbox)

	var tel_title := Label.new()
	tel_title.text = "SNAPSHOT TELEMETRY (READ-ONLY)"
	tel_title.add_theme_font_size_override("font_size", 11)
	tel_title.add_theme_color_override("font_color", Color(0.62, 0.78, 0.98, 1.0))
	tel_vbox.add_child(tel_title)

	_telemetry_label = RichTextLabel.new()
	_telemetry_label.bbcode_enabled = true
	_telemetry_label.fit_content = true
	_telemetry_label.scroll_active = false
	_telemetry_label.selection_enabled = true
	_telemetry_label.add_theme_font_size_override("normal_font_size", 13)
	_telemetry_label.text = "No snapshot loaded."
	tel_vbox.add_child(_telemetry_label)

	# Subtle visual radius scale readout/slider (default 1.0x = exact radii[i])
	var scale_row := HBoxContainer.new()
	scale_row.add_theme_constant_override("separation", 6)
	tel_vbox.add_child(scale_row)

	var scale_label := Label.new()
	scale_label.text = "Visual Scale:"
	scale_label.add_theme_font_size_override("font_size", 12)
	scale_row.add_child(scale_label)

	_scale_slider = HSlider.new()
	_scale_slider.min_value = 0.25
	_scale_slider.max_value = 4.0
	_scale_slider.step = 0.05
	_scale_slider.value = 1.0
	_scale_slider.size_flags_horizontal = Control.SIZE_EXPAND_FILL
	_scale_slider.tooltip_text = "Visual-only radius multiplier (1.00x = exact radii[i]). Does not alter snapshot data."
	_scale_slider.value_changed.connect(_on_scale_changed)
	scale_row.add_child(_scale_slider)

	_scale_value_label = Label.new()
	_scale_value_label.text = "1.00x"
	_scale_value_label.custom_minimum_size = Vector2(44.0, 0.0)
	_scale_value_label.horizontal_alignment = HORIZONTAL_ALIGNMENT_RIGHT
	_scale_value_label.add_theme_font_size_override("font_size", 12)
	scale_row.add_child(_scale_value_label)

	var controls_hint := Label.new()
	controls_hint.text = "Orbit: Drag | Pan: Mid-Drag | Zoom: Wheel | Reset: R"
	controls_hint.add_theme_font_size_override("font_size", 11)
	controls_hint.add_theme_color_override("font_color", Color(0.66, 0.72, 0.80, 0.9))
	tel_vbox.add_child(controls_hint)

	# Bottom playback bar
	var bottom_panel := PanelContainer.new()
	bottom_panel.name = "PlaybackBar"
	bottom_panel.add_theme_stylebox_override("panel", panel_style)
	bottom_panel.mouse_filter = Control.MOUSE_FILTER_STOP
	bottom_panel.anchor_left = 0.0
	bottom_panel.anchor_right = 1.0
	bottom_panel.anchor_top = 1.0
	bottom_panel.anchor_bottom = 1.0
	bottom_panel.offset_left = 12.0
	bottom_panel.offset_right = -12.0
	bottom_panel.offset_top = -62.0
	bottom_panel.offset_bottom = -12.0
	root_ui.add_child(bottom_panel)

	var bottom_row := HBoxContainer.new()
	bottom_row.add_theme_constant_override("separation", 8)
	bottom_panel.add_child(bottom_row)

	_prev_button = Button.new()
	_prev_button.text = "Prev"
	_prev_button.tooltip_text = "Previous frame (Left Arrow)"
	_prev_button.pressed.connect(func() -> void: _step_frame(-1))
	bottom_row.add_child(_prev_button)

	_play_button = Button.new()
	_play_button.text = "Play"
	_play_button.custom_minimum_size = Vector2(68.0, 0.0)
	_play_button.tooltip_text = "Play / Pause (Space)"
	_play_button.pressed.connect(_toggle_play)
	bottom_row.add_child(_play_button)

	_next_button = Button.new()
	_next_button.text = "Next"
	_next_button.tooltip_text = "Next frame (Right Arrow)"
	_next_button.pressed.connect(func() -> void: _step_frame(1))
	bottom_row.add_child(_next_button)

	_scrubber = HSlider.new()
	_scrubber.min_value = 0.0
	_scrubber.max_value = 0.0
	_scrubber.step = 1.0
	_scrubber.value = 0.0
	_scrubber.size_flags_horizontal = Control.SIZE_EXPAND_FILL
	_scrubber.size_flags_vertical = Control.SIZE_SHRINK_CENTER
	_scrubber.value_changed.connect(_on_scrubber_changed)
	bottom_row.add_child(_scrubber)

	var speed_label := Label.new()
	speed_label.text = "Speed:"
	speed_label.add_theme_font_size_override("font_size", 12)
	bottom_row.add_child(speed_label)

	_speed_option = OptionButton.new()
	_speed_option.add_item("0.25x", 0)
	_speed_option.add_item("0.5x", 1)
	_speed_option.add_item("1x", 2)
	_speed_option.add_item("2x", 3)
	_speed_option.add_item("4x", 4)
	_speed_option.select(2)
	_speed_option.item_selected.connect(_on_speed_selected)
	bottom_row.add_child(_speed_option)

	_loop_check = CheckButton.new()
	_loop_check.text = "Loop"
	_loop_check.button_pressed = _loop_enabled
	_loop_check.toggled.connect(_on_loop_toggled)
	bottom_row.add_child(_loop_check)


func _make_panel_style() -> StyleBoxFlat:
	var style := StyleBoxFlat.new()
	style.bg_color = Color(0.08, 0.10, 0.14, 0.84)
	style.border_color = Color(0.30, 0.42, 0.58, 0.55)
	style.border_width_left = 1
	style.border_width_right = 1
	style.border_width_top = 1
	style.border_width_bottom = 1
	style.corner_radius_top_left = 6
	style.corner_radius_top_right = 6
	style.corner_radius_bottom_left = 6
	style.corner_radius_bottom_right = 6
	style.content_margin_left = 10.0
	style.content_margin_right = 10.0
	style.content_margin_top = 7.0
	style.content_margin_bottom = 7.0
	return style


# ------------------------------------------------------------------------------
# CLI & Snapshot Series Loading
# ------------------------------------------------------------------------------

func _resolve_initial_series_dir() -> String:
	var args := PackedStringArray()
	args.append_array(OS.get_cmdline_user_args())
	args.append_array(OS.get_cmdline_args())

	for i in range(args.size()):
		var arg := args[i]
		if arg == "--series" and i + 1 < args.size():
			return args[i + 1].strip_edges()
		if arg.begins_with("--series="):
			return arg.substr("--series=".length()).strip_edges()

	return ProjectSettings.globalize_path(DEFAULT_FALLBACK_REL_PATH)


func load_series(raw_path: String) -> void:
	_set_playing(false)
	_frame_paths = PackedStringArray()
	_frame_cache.clear()
	_current_frame_idx = 0
	_current_snapshot = {}
	_particles_mm.instance_count = 0

	var dir_path := raw_path.strip_edges().trim_suffix("/").trim_suffix("\\")
	_current_series_dir = dir_path

	if dir_path.is_empty():
		_set_status("Please enter a snapshot folder path (containing step_*.json files).", true)
		_sync_scrubber_bounds()
		_update_telemetry_empty()
		return

	var da := DirAccess.open(dir_path)
	if da == null:
		_set_status("Folder not found or unreadable: " + dir_path, true)
		_sync_scrubber_bounds()
		_update_telemetry_empty()
		return

	var matched: Array[String] = []
	da.list_dir_begin()
	var entry := da.get_next()
	while not entry.is_empty():
		if not da.current_is_dir() and entry.begins_with("step_") and entry.ends_with(".json"):
			matched.append(dir_path.path_join(entry))
		entry = da.get_next()
	da.list_dir_end()

	if matched.is_empty():
		_set_status("Folder exists, but no step_*.json snapshots were found in: " + dir_path, true)
		_sync_scrubber_bounds()
		_update_telemetry_empty()
		return

	matched.sort_custom(_compare_step_filenames)
	for fp in matched:
		_frame_paths.append(fp)

	_sync_scrubber_bounds()
	_set_status("Loaded %d snapshot(s) from %s" % [_frame_paths.size(), dir_path], false)
	_show_frame(0, true)


func _compare_step_filenames(a: String, b: String) -> bool:
	var idx_a := _extract_step_number(a.get_file())
	var idx_b := _extract_step_number(b.get_file())
	if idx_a >= 0 and idx_b >= 0 and idx_a != idx_b:
		return idx_a < idx_b
	return a.get_file().naturalnocasecmp_to(b.get_file()) < 0


func _extract_step_number(filename: String) -> int:
	if not filename.begins_with("step_") or not filename.ends_with(".json"):
		return -1
	var stem := filename.substr(5, filename.length() - 10)
	if stem.is_valid_int():
		return stem.to_int()
	return -1


func _load_snapshot_dict(idx: int) -> Dictionary:
	if idx < 0 or idx >= _frame_paths.size():
		return {}

	if _frame_cache.has(idx):
		return _frame_cache[idx] as Dictionary

	var file_path := _frame_paths[idx]
	var f := FileAccess.open(file_path, FileAccess.READ)
	if f == null:
		_set_status("Could not open snapshot file: " + file_path, true)
		return {}

	var raw_text := f.get_as_text()
	f.close()

	var json := JSON.new()
	var err := json.parse(raw_text)
	if err != OK:
		_set_status("JSON parse error in %s (line %d): %s" % [file_path.get_file(), json.get_error_line(), json.get_error_message()], true)
		return {}

	if not (json.data is Dictionary):
		_set_status("Snapshot root must be a JSON object: " + file_path.get_file(), true)
		return {}

	var data := json.data as Dictionary
	_frame_cache[idx] = data
	return data


func _show_frame(idx: int, auto_fit: bool = false) -> void:
	if _frame_paths.is_empty():
		return

	var clamped_idx := clampi(idx, 0, _frame_paths.size() - 1)
	var snapshot := _load_snapshot_dict(clamped_idx)
	if snapshot.is_empty():
		return

	_current_frame_idx = clamped_idx
	_current_snapshot = snapshot

	_updating_scrubber = true
	_scrubber.value = float(clamped_idx)
	_updating_scrubber = false

	_render_snapshot(snapshot)
	_update_telemetry(snapshot)

	if auto_fit:
		_fit_camera_to_snapshot(snapshot)


func _render_snapshot(snapshot: Dictionary) -> void:
	var positions_var: Variant = snapshot.get("positions", [])
	var velocities_var: Variant = snapshot.get("velocities", [])
	var radii_var: Variant = snapshot.get("radii", [])

	if not (positions_var is Array):
		_particles_mm.instance_count = 0
		return

	var positions := positions_var as Array
	var velocities: Array = velocities_var as Array if velocities_var is Array else []
	var radii: Array = radii_var as Array if radii_var is Array else []
	var count := positions.size()

	if _particles_mm.instance_count != count:
		_particles_mm.instance_count = count

	if count == 0:
		return

	# Compute speed range only when in Speed color mode
	var max_speed := 0.0
	if _color_mode == ColorMode.SPEED:
		for i in range(count):
			if i < velocities.size():
				var spd := _to_vec3(velocities[i]).length()
				if spd > max_speed:
					max_speed = spd
		if max_speed <= 1e-12:
			max_speed = 1.0

	var half_n := int(float(count) * 0.5)

	for i in range(count):
		var pos := _to_vec3(positions[i])
		var raw_r := _to_float(radii[i], 0.1) if i < radii.size() else 0.1
		var r := maxf(raw_r * _visual_radius_scale, MIN_RADIUS)

		var basis := Basis().scaled(Vector3(r, r, r))
		_particles_mm.set_instance_transform(i, Transform3D(basis, pos))

		var col: Color
		if _color_mode == ColorMode.CLUMP_HALF:
			if i < half_n:
				col = Color(0.24, 0.72, 0.98, 1.0)
			else:
				col = Color(0.98, 0.56, 0.22, 1.0)
		else:
			var spd := _to_vec3(velocities[i]).length() if i < velocities.size() else 0.0
			var t := clampf(spd / max_speed, 0.0, 1.0)
			col = _speed_ramp_color(t)

		_particles_mm.set_instance_color(i, col)


func _speed_ramp_color(t: float) -> Color:
	# Cool blue -> cyan -> gold -> warm coral
	if t < 0.35:
		return Color(0.18, 0.38, 0.92).lerp(Color(0.20, 0.85, 0.92), t / 0.35)
	if t < 0.7:
		return Color(0.20, 0.85, 0.92).lerp(Color(0.98, 0.86, 0.25), (t - 0.35) / 0.35)
	return Color(0.98, 0.86, 0.25).lerp(Color(0.98, 0.28, 0.22), (t - 0.7) / 0.3)


# ------------------------------------------------------------------------------
# Telemetry Formatting
# ------------------------------------------------------------------------------

func _update_telemetry_empty() -> void:
	_telemetry_label.text = "[color=#b0b8c8]No snapshot loaded.[/color]"


func _update_telemetry(snapshot: Dictionary) -> void:
	var frame_human := _current_frame_idx + 1
	var total_frames := _frame_paths.size()
	var step_val := str(snapshot.get("step", "—"))
	var time_code_val := _format_number(snapshot.get("time_code", null))

	var positions_var: Variant = snapshot.get("positions", [])
	var n_val := (positions_var as Array).size() if positions_var is Array else 0

	var seed_val := str(snapshot.get("seed", "—"))
	var integrator_val := str(snapshot.get("integrator", "—"))
	var precision_val := str(snapshot.get("precision", "—"))
	var energy_str := _format_energy(snapshot.get("energy", null))

	var p_vec := _to_vec3(snapshot.get("momentum", [0.0, 0.0, 0.0]))
	var l_vec := _to_vec3(snapshot.get("angular_momentum", [0.0, 0.0, 0.0]))

	var lines: Array[String] = [
		"[b]Frame:[/b] %d / %d" % [frame_human, total_frames],
		"[b]step:[/b] %s" % step_val,
		"[b]time_code:[/b] %s" % time_code_val,
		"[b]N:[/b] %d" % n_val,
		"[b]seed:[/b] %s" % seed_val,
		"[b]integrator:[/b] %s" % integrator_val,
		"[b]precision:[/b] %s" % precision_val,
		"[b]energy:[/b] %s" % energy_str,
		"[b]|P|:[/b] %s" % _format_sci(p_vec.length(), true),
		"[b]|L|:[/b] %s" % _format_sci(l_vec.length(), true),
	]
	_telemetry_label.text = "\n".join(lines)


func _format_energy(energy_var: Variant) -> String:
	if energy_var == null:
		return "—"
	if energy_var is float or energy_var is int:
		return _format_sci(float(energy_var), true)
	if energy_var is Dictionary:
		var d := energy_var as Dictionary
		var total_v: Variant = d.get("total", d.get("e_total", d.get("E", null)))
		var ke_v: Variant = d.get("ke", d.get("kinetic", null))
		var pe_v: Variant = d.get("pe", d.get("potential", null))
		var parts: Array[String] = []
		if total_v != null:
			parts.append("total=%s" % _format_sci(_to_float(total_v, 0.0), true))
		if ke_v != null:
			parts.append("ke=%s" % _format_sci(_to_float(ke_v, 0.0), false))
		if pe_v != null:
			parts.append("pe=%s" % _format_sci(_to_float(pe_v, 0.0), false))
		if not parts.is_empty():
			return ", ".join(parts)
		return str(d)
	return str(energy_var)


func _format_sci(val: float, use_four_decimals: bool = false) -> String:
	if is_nan(val):
		return "NaN"
	if is_inf(val):
		return "Inf" if val > 0.0 else "-Inf"
	var a := absf(val)
	if a == 0.0:
		return "0.0000e+0" if use_four_decimals else "0.000e+0"
	var exp_i := int(floor(log(a) / log(10.0)))
	var mant := val / pow(10.0, float(exp_i))
	var mant_abs := absf(mant)
	if mant_abs >= 10.0:
		mant = mant / 10.0
		exp_i += 1
	elif mant_abs < 1.0:
		mant = mant * 10.0
		exp_i -= 1
	var mant_str := ("%.4f" % mant) if use_four_decimals else ("%.3f" % mant)
	var sign_exp := "+" if exp_i >= 0 else ""
	return "%se%s%d" % [mant_str, sign_exp, exp_i]


func _format_number(val: Variant) -> String:
	if val == null:
		return "—"
	if val is float or val is int:
		var f := float(val)
		if is_nan(f):
			return "NaN"
		if is_inf(f):
			return "Inf" if f > 0.0 else "-Inf"
		var a := absf(f)
		if a == 0.0:
			return "0"
		if a >= 10000.0 or a < 0.001:
			return _format_sci(f, false)
		return "%.4f" % f
	return str(val)


func _to_float(val: Variant, fallback: float = 0.0) -> float:
	if val is float or val is int:
		var f := float(val)
		if is_nan(f) or is_inf(f):
			return fallback
		return f
	return fallback


func _to_vec3(val: Variant) -> Vector3:
	if val is Array:
		var a := val as Array
		var x := _to_float(a[0], 0.0) if a.size() > 0 else 0.0
		var y := _to_float(a[1], 0.0) if a.size() > 1 else 0.0
		var z := _to_float(a[2], 0.0) if a.size() > 2 else 0.0
		return Vector3(x, y, z)
	return Vector3.ZERO


# ------------------------------------------------------------------------------
# UI Handlers
# ------------------------------------------------------------------------------

func _set_status(msg: String, is_warning: bool) -> void:
	if _status_label == null:
		return
	_status_label.text = msg
	if is_warning:
		_status_label.add_theme_color_override("font_color", Color(1.0, 0.78, 0.42, 1.0))
	else:
		_status_label.add_theme_color_override("font_color", Color(0.76, 0.92, 0.80, 1.0))


func _sync_scrubber_bounds() -> void:
	_updating_scrubber = true
	if _frame_paths.is_empty():
		_scrubber.min_value = 0.0
		_scrubber.max_value = 0.0
		_scrubber.value = 0.0
		_scrubber.editable = false
	else:
		_scrubber.min_value = 0.0
		_scrubber.max_value = float(_frame_paths.size() - 1)
		_scrubber.value = float(_current_frame_idx)
		_scrubber.editable = true
	_updating_scrubber = false


func _on_path_submitted(new_text: String) -> void:
	if _path_edit != null:
		_path_edit.release_focus()
	load_series(new_text)


func _on_load_pressed() -> void:
	if _path_edit != null:
		_path_edit.release_focus()
		load_series(_path_edit.text)


func _toggle_play() -> void:
	if _frame_paths.is_empty():
		return
	_set_playing(not _is_playing)


func _set_playing(playing: bool) -> void:
	_is_playing = playing
	_playback_accum = 0.0
	if _play_button != null:
		_play_button.text = "Pause" if _is_playing else "Play"


func _step_frame(delta_frames: int) -> void:
	if _frame_paths.is_empty():
		return
	_set_playing(false)
	var target := _current_frame_idx + delta_frames
	if _loop_enabled:
		var count := _frame_paths.size()
		target = ((target % count) + count) % count
	else:
		target = clampi(target, 0, _frame_paths.size() - 1)
	_show_frame(target)


func _on_scrubber_changed(value: float) -> void:
	if _updating_scrubber or _frame_paths.is_empty():
		return
	_set_playing(false)
	_show_frame(int(round(value)))


func _on_speed_selected(index: int) -> void:
	var speeds: Array[float] = [0.25, 0.5, 1.0, 2.0, 4.0]
	if index >= 0 and index < speeds.size():
		_playback_speed = speeds[index]


func _on_loop_toggled(pressed: bool) -> void:
	_loop_enabled = pressed


func _on_color_mode_pressed() -> void:
	if _color_mode == ColorMode.CLUMP_HALF:
		_color_mode = ColorMode.SPEED
		_color_button.text = "Color: Speed"
	else:
		_color_mode = ColorMode.CLUMP_HALF
		_color_button.text = "Color: Clump"
	if not _current_snapshot.is_empty():
		_render_snapshot(_current_snapshot)


func _on_scale_changed(value: float) -> void:
	_visual_radius_scale = value
	if _scale_value_label != null:
		_scale_value_label.text = "%.2fx" % value
	if not _current_snapshot.is_empty():
		_render_snapshot(_current_snapshot)
