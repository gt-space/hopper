## Shared time mapping and peak-preserving sampling for on-screen and PDF plots.
extends RefCounted

const Schema = preload("res://Scripts/telemetry_schema.gd")
const TIME := Schema.Column.TIME

static func time_fraction(time: float, start: float, finish: float) -> float:
	if finish <= start:
		return 0.5
	return clampf((time - start) / (finish - start), 0.0, 1.0)

static func value_fraction(value: float, limits: Vector2) -> float:
	if limits.y <= limits.x:
		return 0.5
	return clampf((value - limits.x) / (limits.y - limits.x), 0.0, 1.0)

static func closest_sample(rows: Array[PackedFloat64Array], time: float) -> int:
	if rows.is_empty():
		return -1
	var left := 0
	var right := rows.size() - 1
	while left < right:
		var middle := (left + right) >> 1
		if rows[middle][TIME] < time:
			left = middle + 1
		else:
			right = middle
	if left > 0 and time - rows[left - 1][TIME] <= rows[left][TIME] - time:
		return left - 1
	return left

static func sample_indices(rows: Array[PackedFloat64Array], column: int, pixel_width: float) -> PackedInt32Array:
	var indices := PackedInt32Array()
	var stride := maxi(1, ceili((rows.size() - 2) / maxf(pixel_width * 0.5, 1.0)))
	var first := 0
	while first < rows.size():
		if not Schema.usable_field(rows[first], column):
			first += 1
			continue
		var end := first + 1
		while end < rows.size() and Schema.usable_field(rows[end], column):
			end += 1
		if not indices.is_empty():
			indices.append(-1) # Never join the line across an unavailable measurement.
		_append_segment(rows, column, first, end, stride, indices)
		first = end
	return indices

static func _append_segment(rows: Array[PackedFloat64Array], column: int, first: int, end: int, stride: int, indices: PackedInt32Array) -> void:
	indices.append(first)
	for begin in range(first + 1, end - 1, stride):
		var low := begin
		var high := begin
		for index in range(begin + 1, mini(begin + stride, end - 1)):
			if rows[index][column] < rows[low][column]:
				low = index
			if rows[index][column] > rows[high][column]:
				high = index
		indices.append(mini(low, high))
		if low != high:
			indices.append(maxi(low, high))
	if end > first + 1:
		indices.append(end - 1)

static func format_value(value: float) -> String:
	var magnitude := absf(value)
	if is_finite(magnitude) and (magnitude >= 10000.0 or (magnitude > 0.0 and magnitude < 0.01)):
		# Keep very small and large values short enough for the axis margin.
		var logarithm := log(magnitude) / log(10.0)
		var exponent := floori(logarithm)
		var mantissa := signf(value) * pow(10.0, logarithm - exponent)
		return "%.2fe%d" % [mantissa, exponent]
	return "%.1f" % value if magnitude >= 100.0 else "%.3f" % value
