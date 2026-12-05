## Owns persistent, runtime-loadable vehicle profiles.
extends Node

signal selected_profile_changed(profile: Dictionary)

const VehicleGeometry = preload("res://Scripts/vehicle_geometry.gd")
const LocalStorage = preload("res://Scripts/local_storage.gd")
const DEFAULT_MODEL = preload("res://Prefabs/Rocket.tscn")
const DEFAULT_ID := "hopper-default"
const DEFAULT_PROFILE := {
	"id": DEFAULT_ID,
	"display_name": "Hopper — Default Vehicle",
	"created_unix": 0,
	"model_path": "",
	"dimensions": {"height": 4.88, "width": 1.23, "length": 1.23},
	"rcs_offset": {"x": 0.0, "y": 0.0, "z": 0.0},
	"tvc_offset": {"x": 0.0, "y": 0.0, "z": 0.0},
	"model_scale": 2.0,
	"model_rotation": {"x": 0.0, "y": 0.0, "z": 0.0},
}

var profiles: Array[Dictionary] = [DEFAULT_PROFILE.duplicate(true)]
var selected_id := DEFAULT_ID
var load_warning := ""
var _directory: String

func _init(data_root: String = "user://") -> void:
	_directory = data_root.path_join("vehicles")

func load_from_disk() -> void:
	profiles = [DEFAULT_PROFILE.duplicate(true)]
	selected_id = DEFAULT_ID
	load_warning = ""
	var directory := DirAccess.open(_directory)
	if directory != null:
		for folder in directory.get_directories():
			var profile := _read_profile(folder)
			if not profile.is_empty():
				profiles.append(profile)
	_sort_profiles()
	var selection := ConfigFile.new()
	var selection_path := _directory.path_join("selection.cfg")
	if FileAccess.file_exists(selection_path):
		if selection.load(selection_path) != OK:
			load_warning = "The saved selection could not be read. Loaded the built-in Hopper."
		else:
			var saved_id := str(selection.get_value("vehicle", "selected_id", DEFAULT_ID))
			if _model_available(get_profile(saved_id)):
				selected_id = saved_id
			else:
				load_warning = "The saved vehicle is unavailable. Loaded the built-in Hopper."
	selected_profile_changed.emit(get_selected_profile())

func get_selected_profile() -> Dictionary:
	return get_profile(selected_id)

func get_profile(id: String) -> Dictionary:
	for profile in profiles:
		if profile.get("id", "") == id:
			return profile.duplicate(true)
	return {}

func select_profile(id: String) -> bool:
	var profile := get_profile(id)
	if not _model_available(profile) or not _save_selection(id):
		return false
	selected_id = id
	load_warning = ""
	selected_profile_changed.emit(profile)
	return true

func save_profile(profile: Dictionary) -> bool:
	var id := str(profile.get("id", ""))
	var original := get_profile(id)
	if id == DEFAULT_ID or original.is_empty() or not _valid_fields(profile):
		return false
	var saved := profile.duplicate(true)
	saved["model_path"] = original["model_path"]
	saved["created_unix"] = original["created_unix"]
	if not FileAccess.file_exists(saved["model_path"]) or not _write_profile(saved):
		return false
	for index in profiles.size():
		if profiles[index]["id"] == id:
			profiles[index] = saved
			break
	if id == selected_id:
		selected_profile_changed.emit(saved.duplicate(true))
	return true

func create_profile_from_glb(source_path: String) -> Dictionary:
	if source_path.get_extension().to_lower() != "glb" or not FileAccess.file_exists(source_path):
		return {}
	var stem := source_path.get_file().get_basename().validate_filename()
	if stem.is_empty():
		stem = "vehicle"
	var created := Time.get_unix_time_from_system()
	var id := "vehicle-%s" % Crypto.new().generate_random_bytes(12).hex_encode()
	if DirAccess.make_dir_recursive_absolute(ProjectSettings.globalize_path(_directory)) != OK:
		return {}
	var profile_dir := _directory.path_join(id)
	if DirAccess.make_dir_absolute(ProjectSettings.globalize_path(profile_dir)) != OK:
		return {}
	var target_path := profile_dir.path_join("model.glb")
	if DirAccess.copy_absolute(ProjectSettings.globalize_path(source_path), ProjectSettings.globalize_path(target_path)) != OK:
		_discard_import(profile_dir)
		return {}
	var probe := _load_glb(target_path)
	if probe == null:
		_discard_import(profile_dir)
		return {}
	var size := VehicleGeometry.bounds(probe).size
	probe.free()
	var profile := {
		"id": id,
		"display_name": stem,
		"created_unix": created,
		"model_path": target_path,
		"dimensions": {"height": size.y, "width": size.x, "length": size.z},
		"rcs_offset": {"x": 0.0, "y": 0.0, "z": 0.0},
		"tvc_offset": {"x": 0.0, "y": 0.0, "z": 0.0},
		"model_scale": 1.0,
		"model_rotation": {"x": 0.0, "y": 0.0, "z": 0.0},
	}
	if not _write_profile(profile) or not _save_selection(id):
		_discard_import(profile_dir)
		return {}
	profiles.append(profile.duplicate(true))
	_sort_profiles()
	selected_id = id
	load_warning = ""
	selected_profile_changed.emit(profile.duplicate(true))
	return profile

func instantiate_model(profile: Dictionary) -> Node3D:
	var model: Node3D = DEFAULT_MODEL.instantiate() if profile.get("id") == DEFAULT_ID else _load_glb(str(profile.get("model_path", "")))
	if model == null:
		return null
	var mount := Node3D.new()
	mount.add_child(model)
	mount.scale = Vector3.ONE * float(profile["model_scale"])
	var rotation: Dictionary = profile["model_rotation"]
	mount.rotation_degrees = Vector3(rotation["x"], rotation["y"], rotation["z"])
	# Center in the corrected body frame. Centering before the import rotation
	# lets an off-axis CAD datum move sideways as soon as it is rotated.
	var center := VehicleGeometry.bounds(mount).get_center()
	mount.position = Vector3(-center.x, 0.0, -center.z)
	var pivot := Node3D.new()
	pivot.name = "VehicleModelPivot"
	pivot.add_child(mount)
	return pivot

func _model_available(profile: Dictionary) -> bool:
	if profile.get("id") == DEFAULT_ID:
		return true
	var model := _load_glb(str(profile.get("model_path", "")))
	if model == null:
		return false
	model.free()
	return true

func _load_glb(path: String) -> Node3D:
	var file := FileAccess.open(path, FileAccess.READ) if not path.is_empty() else null
	if file == null:
		return null
	var file_length := file.get_length()
	if file_length < 20 or file.get_32() != 0x46546c67 or file.get_32() != 2 or file.get_32() != file_length:
		return null
	file.close()
	var document := GLTFDocument.new()
	var state := GLTFState.new()
	state.create_animations = false
	if document.append_from_file(path, state) != OK:
		return null
	for key in ["buffers", "images"]:
		for entry: Dictionary in state.json.get(key, []):
			if entry.has("uri") and not str(entry["uri"]).begins_with("data:"):
				return null
	var generated := document.generate_scene(state)
	if generated is Node3D and VehicleGeometry.bounds(generated).has_surface():
		return generated as Node3D
	if generated != null:
		generated.free()
	return null

func _read_profile(id: String) -> Dictionary:
	if id == DEFAULT_ID:
		return {}
	var folder := _directory.path_join(id)
	var model_path := folder.path_join("model.glb")
	var profile_path := folder.path_join("profile.json")
	if not FileAccess.file_exists(profile_path) or not FileAccess.file_exists(model_path):
		return {}
	var json := JSON.new()
	if json.parse(FileAccess.get_file_as_string(profile_path)) != OK:
		return {}
	var profile: Variant = json.data
	if not profile is Dictionary or profile.get("id") != id or not _valid_fields(profile):
		return {}
	if not _is_number(profile.get("created_unix")):
		return {}
	profile["model_path"] = model_path
	return profile

func _valid_fields(profile: Dictionary) -> bool:
	var title: Variant = profile.get("display_name")
	if not title is String or title.strip_edges().is_empty():
		return false
	var scale: Variant = profile.get("model_scale")
	if not _is_number(scale) or scale <= 0.0:
		return false
	return (
		_valid_group(profile.get("dimensions"), ["height", "width", "length"], 0.0)
		and _valid_group(profile.get("rcs_offset"), ["x", "y", "z"])
		and _valid_group(profile.get("tvc_offset"), ["x", "y", "z"])
		and _valid_group(profile.get("model_rotation"), ["x", "y", "z"])
	)

func _valid_group(group: Variant, keys: Array, minimum: float = -INF) -> bool:
	if not group is Dictionary:
		return false
	for key in keys:
		if not _is_number(group.get(key)) or group[key] < minimum:
			return false
	return true

func _is_number(value: Variant) -> bool:
	return (value is int or value is float) and is_finite(float(value))

func _sort_profiles() -> void:
	profiles.sort_custom(func(a: Dictionary, b: Dictionary) -> bool:
		if a["created_unix"] == b["created_unix"]:
			return a["id"] < b["id"]
		return a["created_unix"] < b["created_unix"]
	)

func _write_profile(profile: Dictionary) -> bool:
	var path := _directory.path_join(profile["id"]).path_join("profile.json")
	return LocalStorage.replace_text(path, JSON.stringify(profile, "\t")) == OK

func _save_selection(id: String) -> bool:
	var config := ConfigFile.new()
	config.set_value("vehicle", "selected_id", id)
	return LocalStorage.replace_text(_directory.path_join("selection.cfg"), config.encode_to_text()) == OK

func _discard_import(profile_dir: String) -> void:
	var path := ProjectSettings.globalize_path(profile_dir)
	DirAccess.remove_absolute(path.path_join("model.glb"))
	DirAccess.remove_absolute(path.path_join("profile.json"))
	DirAccess.remove_absolute(path)
