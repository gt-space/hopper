## STORE-01: “A scene-owned flight store owns the ordered samples and run boundaries.”
## STORE-02/LIVE-04: Publish validated replacements, and only evict live rows after archiving them.
extends Node

signal data_changed

const Schema = preload("res://Scripts/telemetry_schema.gd")
const Csv = preload("res://Scripts/telemetry_csv.gd")
const Archive = preload("res://Scripts/telemetry_archive.gd")
const MAX_LIVE_READINGS := 1000
const MAX_APPEND_BATCH := 128

var source_label := "Demo trajectory"
var is_demo := false
var storage_error := ""
var selection_revision := 0
var _runs: Array[Array] = []
var _selected_run := 0
var _live := false
var _archive: Archive
var _live_reference_load := PackedFloat64Array([NAN, NAN])
var _output_root: String

func _init(data_root: String = "user://") -> void:
	_output_root = data_root

func samples() -> Array[PackedFloat64Array]:
	# Publish a read-only array. Writers replace it so consumers of an earlier
	# snapshot can finish drawing or exporting without seeing a partial update.
	if _runs.is_empty():
		return []
	return _runs[_selected_run]

func all_runs() -> Array[Array]:
	return _runs.duplicate()

func run_count() -> int:
	return _runs.size()

func selected_run() -> int:
	return _selected_run

func select_run(index: int) -> void:
	if not _live and index >= 0 and index < _runs.size() and index != _selected_run:
		_selected_run = index
		selection_revision += 1
		data_changed.emit()

func read_csv(path: String) -> Dictionary:
	return Csv.read_flights(path)

func read_reference_points(path: String) -> PackedVector3Array:
	return Csv.read_reference(path)

func replace_rows(replacement: Array[PackedFloat64Array], label: String, demonstration: bool = false) -> void:
	var normalized: Array[PackedFloat64Array] = []
	for row in replacement:
		normalized.append(row if row.size() == Schema.COLUMN_COUNT else Schema.from_compatibility(row))
	var single: Array[Array] = [normalized]
	commit_csv({"runs": single, "label": label, "demonstration": demonstration})

func commit_csv(parsed: Dictionary) -> bool:
	if _live or parsed.has("error") or not parsed.has("runs") or parsed["runs"].is_empty():
		return false
	_archive = null
	_storage_reset()
	_runs = parsed["runs"].duplicate()
	for run in _runs:
		run.make_read_only()
	_selected_run = 0
	source_label = parsed["label"]
	is_demo = parsed.get("demonstration", false)
	selection_revision += 1
	data_changed.emit()
	return true

func is_live() -> bool:
	return _live

func begin_live(source: String, first_batch: Array[PackedFloat64Array], directory: String = "") -> bool:
	if _live or not _valid_live_batch(first_batch, -1.0):
		return false
	var capture := Archive.new(_output_root.path_join("Archives") if directory.is_empty() else directory)
	var error := capture.append([], 0)
	if error != OK:
		storage_error = "Could not create live archive: %s." % error_string(error)
		return false
	_archive = capture
	_live = true
	is_demo = false
	source_label = "UDP %s" % source
	_selected_run = 0
	var initial: Array[PackedFloat64Array] = []
	_runs = [initial]
	_storage_reset()
	selection_revision += 1
	return append_live_batch(first_batch)

func can_append_live() -> bool:
	if not _live:
		return false
	if samples().size() <= MAX_LIVE_READINGS:
		return true
	var recent: Array[PackedFloat64Array] = samples().duplicate()
	if not _trim_live_history(recent):
		return false
	data_changed.emit()
	return true

func append_live_batch(batch: Array[PackedFloat64Array]) -> bool:
	if not _live:
		return false
	var recent: Array[PackedFloat64Array] = samples().duplicate()
	var last_time: float = recent[-1][Schema.Column.TIME] if not recent.is_empty() else -1.0
	if recent.size() > MAX_LIVE_READINGS or not _valid_live_batch(batch, last_time):
		return false
	for row in batch:
		recent.append(row)
		_record_reference_load(row)
	# Even on a disk failure, keep this batch. The session won't append another
	# batch until it can write the overflow, limiting RAM to history + one batch.
	_trim_live_history(recent)
	data_changed.emit()
	return true

func _valid_live_batch(batch: Array[PackedFloat64Array], previous: float) -> bool:
	if batch.is_empty() or batch.size() > MAX_APPEND_BATCH:
		return false
	for row in batch:
		if row.size() != Schema.COLUMN_COUNT or not Schema.usable_sample(row) or row[Schema.Column.TIME] <= previous:
			return false
		previous = row[Schema.Column.TIME]
	return true

func _trim_live_history(recent: Array[PackedFloat64Array]) -> bool:
	var overflow := recent.size() - MAX_LIVE_READINGS
	var written := true
	if overflow > 0:
		var error := _archive.append(recent, overflow)
		if error == OK:
			recent = recent.slice(overflow)
			storage_error = ""
		else:
			written = false
			storage_error = "Archive write failed (%s). New packets are rejected until it recovers. Unwritten rows are kept." % error_string(error)
	recent.make_read_only()
	_runs[0] = recent
	return written

func finish_live() -> bool:
	if not _live:
		return true
	var recent := samples()
	var error := _archive.append(recent, recent.size())
	if error != OK:
		storage_error = "Could not finish the capture (%s). Fix storage and retry. Export CSV can save a separate copy." % error_string(error)
		return false
	storage_error = ""
	_live = false
	data_changed.emit()
	return true

func archive_path() -> String:
	return _archive.path if _archive != null else ""

func export_csv(path: String) -> bool:
	if samples().is_empty():
		return false
	var target := ProjectSettings.globalize_path(path).simplify_path()
	if _archive != null and target.to_lower() == ProjectSettings.globalize_path(_archive.path).simplify_path().to_lower():
		return false
	var temporary := "%s.%d-%d.tmp" % [target, OS.get_process_id(), Time.get_ticks_usec()]
	var file := FileAccess.open(temporary, FileAccess.WRITE)
	if file == null:
		return false
	var saved := _write_export(file)
	file.close()
	if saved and DirAccess.rename_absolute(temporary, target) == OK:
		return true
	DirAccess.remove_absolute(temporary)
	return false

func _write_export(file: FileAccess) -> bool:
	if _archive != null:
		if _archive.copy_committed_to(file) != OK:
			return false
	elif not file.store_line(Csv.header_text()):
		return false
	# A finished capture already contains the tail. An active capture needs the
	# prefix and its still-in-memory window. File replays export every run.
	if _archive == null or _live:
		for run: Array[PackedFloat64Array] in _runs:
			for row in run:
				if not file.store_line(Csv.row_text(row)):
					return false
	file.flush()
	return file.get_error() == OK

func sample_at(index: int) -> PackedFloat64Array:
	var recent := samples()
	return recent[index] if index >= 0 and index < recent.size() else PackedFloat64Array()

func reference_loads() -> PackedFloat64Array:
	if _archive != null:
		return _live_reference_load.duplicate()
	var loads := PackedFloat64Array([NAN, NAN])
	for row in samples():
		for index in 2:
			if not is_finite(loads[index]) and Schema.has_value(row, Schema.Column.FUEL_MASS + index):
				loads[index] = row[Schema.Column.FUEL_MASS + index]
		if is_finite(loads[0]) and is_finite(loads[1]):
			break
	return loads

func _record_reference_load(row: PackedFloat64Array) -> void:
	for index in 2:
		if not is_finite(_live_reference_load[index]) and Schema.has_value(row, Schema.Column.FUEL_MASS + index):
			_live_reference_load[index] = row[Schema.Column.FUEL_MASS + index]

func _storage_reset() -> void:
	_live_reference_load = PackedFloat64Array([NAN, NAN])
	storage_error = ""

func value_range(column: int) -> Vector2:
	var low := INF
	var high := -INF
	for row in samples():
		if Schema.usable_field(row, column):
			low = minf(low, row[column])
			high = maxf(high, row[column])
	return Vector2(low, high)
