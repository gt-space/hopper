## Reusable graph card with hover inspection, collapse control, and pop-out support.
extends Control

const TelemetrySchema = preload("res://Scripts/telemetry_schema.gd")
const Plot = preload("res://Scripts/telemetry_plot.gd")

signal pop_out_requested(graph: Control)
signal expanded_changed(graph: Control, expanded: bool)

var database: Node
var column := TelemetrySchema.Column.UP
var cursor_time := 0.0
var title := "Altitude"
var line_color := Color("58d6ff")
var hover_index := -1
var show_card_controls := true
var _expanded := true
var _expand_toggle: CheckButton
var _open_button: Button
var _series_dirty := true
var _segments: Array[PackedVector2Array] = []
var _limits := Vector2.ZERO
var _start_time := 0.0
var _end_time := 0.0
var _ui_base := Color("101b25")
var _ui_highlight := Color("58d6ff")
var _scroll: ScrollContainer
var _next_series_refresh := 0
var _hover_fraction := NAN

func _ready() -> void:
	custom_minimum_size = Vector2(264, 150)
	mouse_filter = Control.MOUSE_FILTER_STOP
	if show_card_controls:
		_expand_toggle = CheckButton.new()
		_expand_toggle.text = "Expanded"
		_expand_toggle.button_pressed = true
		_expand_toggle.toggled.connect(_set_expanded)
		add_child(_expand_toggle)
		_open_button = Button.new()
		_open_button.text = "Open"
		_open_button.pressed.connect(func(): pop_out_requested.emit(self))
		add_child(_open_button)
	mouse_exited.connect(_clear_hover)
	if database != null:
		database.data_changed.connect(_invalidate_series)
	resized.connect(_layout_graph)
	call_deferred("_layout_graph")

func _find_scroll_container() -> void:
	var parent := get_parent()
	while parent != null and not parent is Window:
		if parent is ScrollContainer:
			_scroll = parent
			return
		parent = parent.get_parent()
	_scroll = null

func _layout_graph() -> void:
	_find_scroll_container()
	if _open_button != null:
		_open_button.position = Vector2(size.x - _open_button.size.x - 8.0, 3.0)
		_expand_toggle.position = Vector2(_open_button.position.x - _expand_toggle.get_combined_minimum_size().x - 8.0, 3.0)
	_invalidate_series()

func _invalidate_series() -> void:
	_series_dirty = true
	if database != null and not database.is_live():
		_next_series_refresh = 0
		queue_redraw()

func _on_screen() -> bool:
	return is_visible_in_tree() and (_scroll == null or get_global_rect().intersects(_scroll.get_global_rect()))

func set_cursor_time(time: float) -> void:
	if cursor_time != time:
		cursor_time = time
		if _expanded and _on_screen():
			queue_redraw()

func _process(_delta: float) -> void:
	if _expanded and _series_dirty and _on_screen() and Time.get_ticks_msec() >= _next_series_refresh:
		queue_redraw()

func apply_presentation(colors: Dictionary) -> void:
	_ui_base = colors["ui_base"]
	_ui_highlight = colors["ui_highlight"]
	line_color = _ui_highlight.lightened(0.08)
	queue_redraw()

func _set_expanded(expanded: bool) -> void:
	_expanded = expanded
	custom_minimum_size.y = 150.0 if expanded else 32.0
	_expand_toggle.text = "Expanded" if expanded else "Collapsed"
	expanded_changed.emit(self, expanded)
	_layout_graph()
	queue_redraw()

func _gui_input(event: InputEvent) -> void:
	if not _expanded or not event is InputEventMouseMotion:
		return
	var plot := _plot_rect()
	var motion := event as InputEventMouseMotion
	var mouse: Vector2 = motion.position
	if plot.has_point(mouse) and database != null and not database.samples().is_empty():
		_hover_fraction = (mouse.x - plot.position.x) / plot.size.x
	else:
		_clear_hover()
	queue_redraw()

func _clear_hover() -> void:
	hover_index = -1
	_hover_fraction = NAN
	queue_redraw()

func _draw() -> void:
	var rect := Rect2(Vector2.ZERO, size).grow(-3.0)
	draw_style_box(_panel_style(), rect)
	var title_width := _open_button.position.x - 16.0 if _open_button != null else size.x - 16.0
	if _expand_toggle != null:
		title_width = _expand_toggle.position.x - 16.0
	draw_string(ThemeDB.fallback_font, Vector2(9, 20), title, HORIZONTAL_ALIGNMENT_LEFT, maxf(title_width, 1.0), 14, Color.WHITE)
	if not _expanded:
		return
	if not _on_screen():
		_series_dirty = true
		return
	if database == null or database.samples().is_empty():
		draw_string(ThemeDB.fallback_font, rect.get_center() + Vector2(-46, 5), "Waiting for data", HORIZONTAL_ALIGNMENT_LEFT, -1, 12, Color("a9b9c6"))
		return
	var plot := _plot_rect()
	if _series_dirty and Time.get_ticks_msec() >= _next_series_refresh:
		_rebuild_series(plot)
	if _segments.is_empty():
		draw_string(ThemeDB.fallback_font, rect.get_center() + Vector2(-38, 5), "Unavailable", HORIZONTAL_ALIGNMENT_LEFT, -1, 12, Color("a9b9c6"))
		return
	for i in range(1, 5):
		var y := plot.position.y + plot.size.y * float(i) / 5.0
		draw_line(Vector2(plot.position.x, y), Vector2(plot.end.x, y), Color("223848"), 1.0)
	for segment in _segments:
		if segment.size() > 1:
			draw_polyline(segment, line_color, 1.8, true)
		else:
			draw_circle(segment[0], 2.5, line_color, true, -1.0, true)
	var current_x := _time_x(cursor_time, plot)
	draw_line(Vector2(current_x, plot.position.y), Vector2(current_x, plot.end.y), Color("ffd166"), 1.0)
	draw_line(Vector2(plot.position.x, plot.end.y), Vector2(plot.end.x, plot.end.y), Color("355166"), 1.0)
	draw_string(ThemeDB.fallback_font, plot.position + Vector2(2, 13), _format_value(_limits.y), HORIZONTAL_ALIGNMENT_LEFT, -1, 10, Color("9eb2c1"))
	if _limits.x != _limits.y:
		draw_string(ThemeDB.fallback_font, plot.position + Vector2(2, plot.size.y), _format_value(_limits.x), HORIZONTAL_ALIGNMENT_LEFT, -1, 10, Color("9eb2c1"))
	_draw_time_axis(plot)
	if is_finite(_hover_fraction):
		hover_index = Plot.closest_sample(database.samples(), lerpf(_start_time, _end_time, _hover_fraction))
	if hover_index >= 0:
		_draw_hover(plot)

func _rebuild_series(plot: Rect2) -> void:
	var rows: Array[PackedFloat64Array] = database.samples()
	_limits = database.value_range(column)
	_start_time = rows[0][TelemetrySchema.Column.TIME]
	_end_time = rows[-1][TelemetrySchema.Column.TIME]
	_segments.clear()
	if _limits.is_finite():
		var segment := PackedVector2Array()
		for index in Plot.sample_indices(rows, column, plot.size.x):
			if index < 0:
				_segments.append(segment)
				segment = PackedVector2Array()
			else:
				segment.append(_point_for(rows[index], plot))
		if not segment.is_empty():
			_segments.append(segment)
	_series_dirty = false
	_next_series_refresh = Time.get_ticks_msec() + 100 if database.is_live() else 0

func _plot_rect() -> Rect2:
	return Rect2(Vector2(9, 36), Vector2(maxf(size.x - 18.0, 1.0), maxf(size.y - 56.0, 1.0)))

func _draw_time_axis(plot: Rect2) -> void:
	var style := Color("9eb2c1")
	var font := ThemeDB.fallback_font
	var divisions := 2 if plot.size.x < 450.0 else 4
	for index in range(divisions + 1):
		if _start_time == _end_time and index != divisions / 2.0:
			continue
		var fraction := float(index) / divisions
		var text := "%.2f s" % lerpf(_start_time, _end_time, fraction)
		var width := font.get_string_size(text, HORIZONTAL_ALIGNMENT_LEFT, -1, 10).x
		var x := lerpf(plot.position.x, plot.end.x, fraction)
		draw_line(Vector2(x, plot.end.y), Vector2(x, plot.end.y + 3.0), style)
		var label_x := clampf(x - width * 0.5, plot.position.x, plot.end.x - width)
		draw_string(font, Vector2(label_x, plot.end.y + 14.0), text, HORIZONTAL_ALIGNMENT_LEFT, -1, 10, style)

func _time_x(time: float, plot: Rect2) -> float:
	return plot.position.x + plot.size.x * Plot.time_fraction(time, _start_time, _end_time)

func _point_for(row: PackedFloat64Array, plot: Rect2) -> Vector2:
	return Vector2(_time_x(row[TelemetrySchema.Column.TIME], plot), plot.end.y - plot.size.y * Plot.value_fraction(row[column], _limits))

func _draw_hover(plot: Rect2) -> void:
	var reading: PackedFloat64Array = database.sample_at(hover_index)
	if reading.is_empty():
		return
	var available := TelemetrySchema.usable_field(reading, column)
	var point := _point_for(reading, plot) if available else Vector2(_time_x(reading[0], plot), plot.position.y)
	draw_line(Vector2(point.x, plot.position.y), Vector2(point.x, plot.end.y), Color("ffffffaa"), 1.0)
	if available:
		draw_circle(point, 3.5, Color.WHITE)
	var text := "%.3f s   |   %s" % [reading[TelemetrySchema.Column.TIME], _format_value(reading[column]) if available else "Unavailable"]
	var text_size := ThemeDB.fallback_font.get_string_size(text, HORIZONTAL_ALIGNMENT_LEFT, -1, 12)
	var tooltip := Rect2(point + Vector2(8, -30), text_size + Vector2(12, 10))
	if tooltip.end.x > size.x - 5:
		tooltip.position.x = maxf(5.0, point.x - tooltip.size.x - 8)
	if tooltip.position.y < 28:
		tooltip.position.y = point.y + 8
	draw_style_box(_tooltip_style(), tooltip)
	draw_string(ThemeDB.fallback_font, tooltip.position + Vector2(6, 15), text, HORIZONTAL_ALIGNMENT_LEFT, -1, 12, Color.WHITE)

func _format_value(value: float) -> String:
	var value_unit := TelemetrySchema.unit(column)
	var number := Plot.format_value(value)
	return "%s %s" % [number, value_unit] if not value_unit.is_empty() else number

func _panel_style() -> StyleBoxFlat:
	var style := StyleBoxFlat.new()
	style.bg_color = Color(_ui_base.darkened(0.42), 0.90)
	style.border_color = _ui_highlight.darkened(0.48)
	style.set_border_width_all(1)
	style.corner_radius_top_left = 6
	style.corner_radius_top_right = 6
	style.corner_radius_bottom_left = 6
	style.corner_radius_bottom_right = 6
	return style

func _tooltip_style() -> StyleBoxFlat:
	var style := _panel_style()
	style.bg_color = Color("071019f5")
	style.border_color = _ui_highlight
	return style
