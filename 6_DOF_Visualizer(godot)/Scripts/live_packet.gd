## LIVE-01: “Receive one UTF-8 JSON object per UDP datagram on the configured local interface and port.”
## DATA-01/03: Only known numeric fields contribute a measurement; null means unavailable.
extends RefCounted

const Schema = preload("res://Scripts/telemetry_schema.gd")
const MAX_BYTES := 4096
const VERSION := 1

var _flat_json := RegEx.new()
var _exponents := RegEx.new()

func _init() -> void:
	# The v1 envelope is deliberately flat and numeric. Check the wire grammar
	# before Godot's permissive JSON parser (e.g. it accepts trailing commas).
	var space := r"[ \t\r\n]*"
	var number := r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?"
	var member := '"[A-Za-z_][A-Za-z_0-9]*"' + space + ":" + space + "(?:null|" + number + ")"
	_flat_json.compile(r"\A" + space + r"\{" + space + "(?:" + member + "(?:" + space + "," + space + member + ")*)?" + space + r"\}" + space + r"\z")
	_exponents.compile(r"[eE][+-]?0*([0-9]+)(?=[ \t\r\n,}])")

func decode(packet: PackedByteArray) -> PackedFloat64Array:
	if packet.is_empty() or packet.size() > MAX_BYTES:
		return PackedFloat64Array()
	# All v1 wire tokens are ASCII (a subset of UTF-8). Reject NUL, non-ASCII,
	# and any byte changed or dropped during decoding.
	var text := packet.get_string_from_ascii()
	if text.to_ascii_buffer() != packet or _flat_json.search(text) == null:
		return PackedFloat64Array()
	for exponent in _exponents.search_all(text):
		var magnitude := exponent.get_string(1)
		if magnitude.length() > 3 or magnitude.to_int() > 324:
			return PackedFloat64Array()
	var parsed: Variant = JSON.parse_string(text)
	if not parsed is Dictionary:
		return PackedFloat64Array()
	var fields: Dictionary = parsed
	if fields.size() != text.count(",") + 1 or fields.get("schema_version", VERSION) != VERSION:
		return PackedFloat64Array()
	var row := Schema.empty_row()
	for key in fields:
		var value: Variant = fields[key]
		if value == null:
			continue
		if (not value is float and not value is int) or not is_finite(float(value)):
			return PackedFloat64Array()
		var index := Schema.FIELD_NAMES.find(key)
		if index >= 0:
			row[index] = float(value)
	return row if Schema.usable_sample(row) else PackedFloat64Array()
