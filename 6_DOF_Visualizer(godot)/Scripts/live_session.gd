## LIVE-02: “Start a session when the first valid expected datagram arrives and the operator has approved replacing any loaded flight.”
## LIVE-03: Source and freshness are based on accepted datagrams, not on the review playhead.
extends Node

signal started
signal startup_failed(message: String)

const Database = preload("res://Scripts/telemetry_database.gd")
const Packet = preload("res://Scripts/live_packet.gd")
const DEFAULT_ADDRESS := "127.0.0.1"
const DEFAULT_PORT := 8080
const DEFAULT_STALE_SECONDS := 2.0
const MAX_PER_FRAME := Database.MAX_APPEND_BATCH
const PENDING_LIMIT := Database.MAX_APPEND_BATCH

var accepted := 0
var malformed := 0
var out_of_order := 0
var other_sender := 0
var storage_dropped := 0
var preview_discarded := 0
var bind_address := DEFAULT_ADDRESS
var stale_seconds := DEFAULT_STALE_SECONDS
var _database: Database
var _socket := PacketPeerUDP.new()
var _parser := Packet.new()
var _approved := false
var _pending: Array[PackedFloat64Array] = []
var _sender_ip := ""
var _sender_port := 0
var _newest_time := -1.0
var _arrival_ms := -1
var _retry_storage_at := 0
var _archive_directory := ""

func _init(data: Database) -> void:
	_database = data

func listen(address: String, port: int, stale_after: float, archive_directory: String = "") -> Error:
	if is_listening() or port < 0 or port > 65535 or not is_finite(stale_after) or stale_after <= 0.0 or not valid_archive_directory(archive_directory):
		return ERR_INVALID_PARAMETER
	if address != "*" and not address.is_valid_ip_address():
		return ERR_INVALID_PARAMETER
	var error := _socket.bind(port, address)
	if error != OK:
		_socket.close()
		return error
	bind_address = address
	stale_seconds = stale_after
	_archive_directory = archive_directory
	_approved = false
	_pending.clear()
	_sender_ip = ""
	_sender_port = 0
	_newest_time = -1.0
	_arrival_ms = -1
	_retry_storage_at = 0
	accepted = 0
	malformed = 0
	out_of_order = 0
	other_sender = 0
	storage_dropped = 0
	preview_discarded = 0
	return OK

static func valid_archive_directory(directory: String) -> bool:
	return directory.is_empty() or (directory.is_absolute_path() and
		(not directory.contains("://") or directory.begins_with("user://")))

func approve_replacement() -> void:
	if is_listening():
		_approved = true
		_start_if_ready()

func stop() -> bool:
	if not _database.finish_live():
		return false
	_socket.close()
	_pending.clear()
	_approved = false
	return true

func is_listening() -> bool:
	return _socket.is_bound()

func local_port() -> int:
	return _socket.get_local_port() if is_listening() else 0

func sender_label() -> String:
	if _sender_ip.is_empty():
		return "No telemetry source yet"
	return _endpoint(_sender_ip, _sender_port)

func listener_label() -> String:
	return _endpoint(bind_address, local_port())

func _endpoint(ip: String, port: int) -> String:
	return "[%s]:%d" % [ip, port] if ip.contains(":") else "%s:%d" % [ip, port]

func rejected_count() -> int:
	return malformed + out_of_order + other_sender + storage_dropped

func age_seconds() -> float:
	return (Time.get_ticks_msec() - _arrival_ms) / 1000.0 if _arrival_ms >= 0 else INF

func is_stale() -> bool:
	return age_seconds() >= stale_seconds

func waiting_message() -> String:
	var state := "Waiting for one valid JSON sample." if _pending.is_empty() else "Valid data from %s. Not recording until you approve replacement." % sender_label()
	if _approved and _pending.is_empty():
		state += " Replacement approved."
	if preview_discarded > 0:
		state += " %d packets fell out of the pre-approval preview." % preview_discarded
	return "Listening on UDP %s\n%s\nRejected packets: %d" % [listener_label(), state, rejected_count()]

func _process(_delta: float) -> void:
	if not is_listening():
		return
	var queued := mini(MAX_PER_FRAME, _socket.get_available_packet_count())
	if queued == 0:
		return
	var active := _database.is_live()
	var now := Time.get_ticks_msec()
	var can_record := true
	if active and not _database.storage_error.is_empty():
		can_record = now >= _retry_storage_at and _database.can_append_live()
		if now >= _retry_storage_at:
			_retry_storage_at = now + 1000
	var batch: Array[PackedFloat64Array] = []
	var candidate_time := _newest_time
	for packet_index in queued:
		var bytes := _socket.get_packet()
		if _socket.get_packet_error() != OK:
			malformed += 1
			continue
		var sender_ip := _socket.get_packet_ip()
		var sender_port := _socket.get_packet_port()
		if not _sender_ip.is_empty() and (sender_ip != _sender_ip or sender_port != _sender_port):
			other_sender += 1
			continue
		var row := _parser.decode(bytes)
		if row.is_empty():
			malformed += 1
			continue
		if row[0] <= candidate_time:
			out_of_order += 1
			continue
		if not can_record:
			storage_dropped += 1
			continue
		_sender_ip = sender_ip
		_sender_port = sender_port
		candidate_time = row[0]
		batch.append(row)
	if batch.is_empty():
		return
	if active:
		if not _database.append_live_batch(batch):
			storage_dropped += batch.size()
			return
		accepted += batch.size()
	else:
		_pending.append_array(batch)
		if _pending.size() > PENDING_LIMIT:
			preview_discarded += _pending.size() - PENDING_LIMIT
			_pending = _pending.slice(-PENDING_LIMIT)
	_newest_time = candidate_time
	_arrival_ms = now
	_start_if_ready()

func _start_if_ready() -> void:
	if not _approved or _pending.is_empty():
		return
	if _database.begin_live(sender_label(), _pending, _archive_directory):
		accepted = _pending.size()
		_pending.clear()
		started.emit()
	else:
		_socket.close()
		_pending.clear()
		_approved = false
		startup_failed.emit(_database.storage_error if not _database.storage_error.is_empty() else "Could not start a valid capture.")
