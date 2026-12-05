## LIVE-01: Replay one telemetry CSV run as one v1 JSON sample per UDP datagram.
## DATA-01/04/05: Reuse the visualizer's CSV field names, legacy layouts, and run boundaries.
extends SceneTree

const Csv = preload("res://Scripts/telemetry_csv.gd")
const Schema = preload("res://Scripts/telemetry_schema.gd")
const Live = preload("res://Scripts/live_session.gd")
const Packet = preload("res://Scripts/live_packet.gd")
const TIME := Schema.Column.TIME
const USEC_PER_SECOND := 1000000.0
const HELP := """Replay a telemetry CSV into the Hopper visualizer's Live Session.

Usage:
  godot --headless --path . --script res://Tools/csv_udp_sender.gd -- <csv path> [options]

Options:
  --host <IP>      Visualizer's destination IP (default 127.0.0.1).
  --port <port>    Visualizer's UDP port (default 8080).
  --run <number>   Flight in a multi-run CSV, starting at 1 (default 1).
  --speed <factor> Change wall-clock pace without changing packet timestamps (default 1).
  --max-hz <rate>  Thin dense data to this many updates per wall-clock second.
                   0 keeps all distinct timestamps (default 0). Keep both endpoints.
  --help           Show this help.
"""

func _initialize() -> void:
	_run.call_deferred()

func _run() -> void:
	var args := OS.get_cmdline_user_args()
	if "--help" in args or "-h" in args:
		print(HELP)
		quit()
		return
	var options := _parse_args(args)
	if options.has("error"):
		printerr(options["error"])
		print(HELP)
		quit(2)
		return
	quit(_replay(options))

func _parse_args(args: PackedStringArray) -> Dictionary:
	if args.is_empty() or args[0].begins_with("--"):
		return {"error": "Specify a telemetry CSV path after Godot's -- separator."}
	var flags := {"--host": Live.DEFAULT_ADDRESS, "--port": str(Live.DEFAULT_PORT),
		"--run": "1", "--speed": "1", "--max-hz": "0"}
	for index in range(1, args.size(), 2):
		var flag := args[index]
		if not flags.has(flag):
			return {"error": "Unknown option: %s" % flag}
		if index + 1 >= args.size() or args[index + 1].begins_with("--"):
			return {"error": "Missing value for %s." % flag}
		flags[flag] = args[index + 1]

	var host: String = flags["--host"]
	if host.to_lower() == "localhost":
		host = Live.DEFAULT_ADDRESS
	if not host.is_valid_ip_address() or host in ["0.0.0.0", "::", "255.255.255.255"]:
		return {"error": "Use --host with the receiving computer's IP address, not a wildcard or broadcast address."}
	var port: int = flags["--port"].to_int() if flags["--port"].is_valid_int() else 0
	if port < 1 or port > 65535:
		return {"error": "--port must be a whole number from 1 to 65535."}
	var run: int = flags["--run"].to_int() if flags["--run"].is_valid_int() else 0
	if run < 1:
		return {"error": "--run must be a flight number starting at 1."}
	var speed: float = flags["--speed"].to_float() if flags["--speed"].is_valid_float() else NAN
	if not is_finite(speed) or speed <= 0.0:
		return {"error": "--speed must be a positive number."}
	var max_hz: float = flags["--max-hz"].to_float() if flags["--max-hz"].is_valid_float() else NAN
	if not is_finite(max_hz) or max_hz < 0.0:
		return {"error": "--max-hz must be zero or a positive number."}
	return {"path": args[0], "host": host, "port": port, "run": run, "speed": speed, "max_hz": max_hz}

func _replay(options: Dictionary) -> int:
	var parsed := Csv.read_flights(options["path"])
	if parsed.has("error"):
		printerr(parsed["error"])
		return 1
	var runs: Array[Array] = parsed["runs"]
	var run: int = options["run"]
	if run > runs.size():
		printerr("Flight %d does not exist. This CSV has %d flight(s)." % [run, runs.size()])
		return 1
	var rows: Array[PackedFloat64Array] = runs[run - 1]
	var distinct := _unique_times(rows)
	var speed: float = options["speed"]
	var max_hz: float = options["max_hz"]
	var samples := _limit_rate(distinct, speed / max_hz) if max_hz > 0.0 else distinct
	var first_time := samples[0][TIME]
	var duration := (samples[-1][TIME] - first_time) / speed
	if not is_finite(duration):
		printerr("The selected timestamps and speed produce a nonfinite playback duration.")
		return 1

	var host: String = options["host"]
	var port: int = options["port"]
	var destination := "[%s]:%d" % [host, port] if host.contains(":") else "%s:%d" % [host, port]
	var peer := PacketPeerUDP.new()
	var error := peer.set_dest_address(host, port)
	if error != OK:
		printerr("Could not set UDP destination %s: %s." % [destination, error_string(error)])
		return 1

	print("%s: flight %d of %d. Sending %d packets to %s over %.3f s at %sx." % [
		parsed["label"], run, runs.size(), samples.size(), destination, duration, speed,
	])
	if parsed["rejected"] > 0 or distinct.size() < rows.size() or samples.size() < distinct.size():
		print("Skipped %d invalid CSV rows, %d duplicate timestamps in this flight, and %d samples for the rate cap." % [
			parsed["rejected"], rows.size() - distinct.size(), distinct.size() - samples.size(),
		])
	var started_at := Time.get_ticks_usec()
	for index in samples.size():
		var row := samples[index]
		var payload := _packet_for(row)
		if payload.size() > Packet.MAX_BYTES:
			printerr("Packet at time %s exceeds the visualizer's %d-byte limit. Sent %d packets before stopping." % [
				row[TIME], Packet.MAX_BYTES, index,
			])
			return 1
		_wait_for_sample(started_at, (row[TIME] - first_time) / speed)
		error = peer.put_packet(payload)
		if error != OK:
			printerr("UDP send failed at time %s (%s). Sent %d packets before stopping." % [row[TIME], error_string(error), index])
			return 1
	peer.close()
	print("Sent %d UDP packets in %.3f s. Stop Live in the visualizer to finalize its capture." % [
		samples.size(), (Time.get_ticks_usec() - started_at) / USEC_PER_SECOND,
	])
	return 0

func _unique_times(rows: Array[PackedFloat64Array]) -> Array[PackedFloat64Array]:
	var distinct: Array[PackedFloat64Array] = []
	for row in rows:
		if not distinct.is_empty() and distinct[-1][TIME] == row[TIME]:
			# The live listener requires increasing time. Match the replay clock's
			# rule of using the last sample at a repeated timestamp.
			distinct[-1] = row
		else:
			distinct.append(row)
	return distinct

func _limit_rate(rows: Array[PackedFloat64Array], min_source_gap: float) -> Array[PackedFloat64Array]:
	if rows.size() < 3:
		return rows
	var selected: Array[PackedFloat64Array] = [rows[0]]
	var end_time := rows[-1][TIME]
	for index in range(1, rows.size() - 1):
		var time := rows[index][TIME]
		if time - selected[-1][TIME] >= min_source_gap and end_time - time >= min_source_gap:
			selected.append(rows[index])
	selected.append(rows[-1])
	return selected

func _packet_for(row: PackedFloat64Array) -> PackedByteArray:
	var fields := {"schema_version": Packet.VERSION}
	for field in Schema.COLUMN_COUNT:
		if Schema.has_value(row, field):
			fields[Schema.FIELD_NAMES[field]] = row[field]
	return JSON.stringify(fields, "", false, true).to_utf8_buffer()

func _wait_for_sample(started_at: int, target_seconds: float) -> void:
	# This is the headless sender process, not the visualizer's rendering thread.
	# Use a monotonic deadline per sample instead of accumulating sleep error.
	while true:
		var remaining := target_seconds - (Time.get_ticks_usec() - started_at) / USEC_PER_SECOND
		if remaining <= 0.0:
			return
		OS.delay_usec(ceili(minf(remaining, 0.05) * USEC_PER_SECOND))
