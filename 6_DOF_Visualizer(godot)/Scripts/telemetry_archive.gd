## LIVE-04: “Append older samples to the capture archive in order.”
## STORE-02: “Retain unarchived samples in memory when a write fails.”
extends RefCounted

const Csv = preload("res://Scripts/telemetry_csv.gd")
const COPY_BLOCK_BYTES := 65536

var path: String
var _committed_bytes := 0

func _init(directory: String) -> void:
	var stamp := Time.get_datetime_string_from_system().replace(":", "-")
	path = directory.path_join("telemetry_%s_%d_%d.csv" % [stamp, OS.get_process_id(), Time.get_ticks_usec()])

func append(rows: Array[PackedFloat64Array], count: int) -> Error:
	var folder := ProjectSettings.globalize_path(path.get_base_dir())
	var result := DirAccess.make_dir_recursive_absolute(folder)
	if result != OK:
		return result
	var flags := FileAccess.READ_WRITE if FileAccess.file_exists(path) else FileAccess.WRITE
	var file := FileAccess.open(path, flags)
	if file == null:
		return FileAccess.get_open_error()
	if file.get_length() < _committed_bytes:
		return ERR_FILE_CORRUPT
	# Discard only an uncommitted tail from a failed write to this capture.
	# Keeping the checkpoint prevents duplicate rows if the write is retried.
	if file.get_length() > _committed_bytes:
		result = file.resize(_committed_bytes)
		if result != OK:
			return result
	file.seek(_committed_bytes)
	if _committed_bytes == 0 and not file.store_line(Csv.header_text()):
		return ERR_FILE_CANT_WRITE
	for index in count:
		if not file.store_line(Csv.row_text(rows[index])):
			return ERR_FILE_CANT_WRITE
	file.flush()
	result = file.get_error()
	if result == OK:
		_committed_bytes = file.get_position()
	return result

func copy_committed_to(destination: FileAccess) -> Error:
	var capture := FileAccess.open(path, FileAccess.READ)
	if capture == null:
		return FileAccess.get_open_error()
	var remaining := _committed_bytes
	while remaining > 0:
		var count := mini(remaining, COPY_BLOCK_BYTES)
		var block := capture.get_buffer(count)
		if block.size() != count:
			return ERR_FILE_CORRUPT
		if not destination.store_buffer(block):
			return ERR_FILE_CANT_WRITE
		remaining -= count
	return OK
