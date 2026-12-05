## PLAY-01/02: Timestamp playback, sample stepping, and the five-second replay loop.
## LIVE-03: “Pausing or scrubbing leaves the receiver and archive active while holding the playhead for review.”
extends Node

signal frame_changed(start_index: int, end_index: int, interpolation: float)

const LOOP_DELAY_SECONDS := 5.0

var sample_count := 0
var index := 0
# Playback stays paused until the visualization workspace is opened.  The
# dashboard is constructed behind the Main Menu, so starting paused prevents a
# hidden mission from advancing before the user presses Load Mission.
var is_playing := false
var is_following_live := false
var speed := 1.0
var loop_enabled := false
var _timestamps := PackedFloat64Array()
var _playhead := 0.0
var _loop_delay_remaining := -1.0
var _streaming := false

func set_rows(rows: Array[PackedFloat64Array], streaming: bool = false) -> bool:
	var was_empty := _timestamps.is_empty()
	var starting_live := streaming and not _streaming
	var history_expired := streaming and _streaming and not is_following_live and not was_empty \
		and not rows.is_empty() and _playhead < rows[0][0]
	_streaming = streaming
	if not streaming:
		is_following_live = false
	sample_count = rows.size()
	_timestamps.resize(sample_count)
	for row_index in sample_count:
		_timestamps[row_index] = rows[row_index][0]
	if starting_live and sample_count > 0:
		_follow_latest()
	elif sample_count == 0 or was_empty:
		_rewind()
	elif is_following_live:
		_playhead = _timestamps[-1]
	else:
		_playhead = clampf(_playhead, _timestamps[0], _timestamps[-1])
	_update_index()
	return history_expired

func rewind_and_pause() -> void:
	_rewind()
	_update_index()
	pause()
	emit_current_frame()

func restart_playing() -> void:
	_rewind()
	is_following_live = false
	is_playing = true
	_update_index()
	emit_current_frame()

func _rewind() -> void:
	index = 0
	_playhead = _timestamps[0] if not _timestamps.is_empty() else 0.0
	_loop_delay_remaining = -1.0

func toggle_playing() -> void:
	if is_playing:
		pause()
		return
	if not is_playing and not _streaming and sample_count > 1 and index == sample_count - 1:
		restart_playing()
		return
	if not _streaming or sample_count > 0 and index < sample_count - 1:
		is_playing = true

func pause() -> void:
	is_following_live = false
	is_playing = false

func to_live() -> void:
	if _streaming and sample_count > 0:
		_follow_latest()
		emit_current_frame()

func _follow_latest() -> void:
	_playhead = _timestamps[-1]
	index = sample_count - 1
	is_playing = true
	is_following_live = true
	speed = 1.0
	_loop_delay_remaining = -1.0

func set_speed(multiplier: float) -> void:
	speed = multiplier

func set_loop_enabled(enabled: bool) -> void:
	loop_enabled = enabled
	if not loop_enabled:
		_loop_delay_remaining = -1.0

func step(amount: int) -> void:
	pause()
	_loop_delay_remaining = -1.0
	index = clampi(index + amount, 0, maxi(sample_count - 1, 0))
	if not _timestamps.is_empty():
		_playhead = _timestamps[index]
	emit_current_frame()

func scrub_to(value: float) -> void:
	if _streaming:
		pause()
	_loop_delay_remaining = -1.0
	index = clampi(roundi(value), 0, maxi(sample_count - 1, 0))
	if not _timestamps.is_empty():
		_playhead = _timestamps[index]
	emit_current_frame()

func emit_current_frame() -> void:
	if sample_count == 0:
		return
	var next_index := mini(index + 1, sample_count - 1)
	var interval := _timestamps[next_index] - _timestamps[index]
	if interval <= 0.0 or _playhead <= _timestamps[index]:
		frame_changed.emit(index, index, 0.0)
	else:
		frame_changed.emit(index, next_index, clampf((_playhead - _timestamps[index]) / interval, 0.0, 1.0))

func _update_index() -> void:
	# Direct lookup skips obsolete samples on both a fast replay and a live trim.
	index = maxi(0, _timestamps.bsearch(_playhead, false) - 1)

func _process(delta: float) -> void:
	if not is_playing or is_following_live or sample_count < 2:
		return
	if _loop_delay_remaining >= 0.0:
		_loop_delay_remaining -= delta
		if _loop_delay_remaining <= 0.0:
			restart_playing()
		return
	_playhead += delta * speed
	if _playhead >= _timestamps[-1]:
		_playhead = _timestamps[-1]
		index = sample_count - 1
		emit_current_frame()
		if _streaming:
			is_playing = false
			return
		if loop_enabled:
			_loop_delay_remaining = LOOP_DELAY_SECONDS
		else:
			is_playing = false
		return
	_update_index()
	emit_current_frame()
