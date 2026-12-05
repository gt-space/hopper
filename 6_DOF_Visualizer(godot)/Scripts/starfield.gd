## Shared space backdrop. All effects stay inside the control's visible area.
extends Control

var animated := false
var _stars := PackedVector2Array()
var _brightness := PackedFloat32Array()
var _radii := PackedFloat32Array()
var _phase := 0.0

func _ready() -> void:
	mouse_filter = Control.MOUSE_FILTER_IGNORE
	var random := RandomNumberGenerator.new()
	random.seed = 213671
	var spread := 1.5 if animated else 1.0
	for index in (350 if animated else 180):
		var point := (Vector2(random.randf(), random.randf()) - Vector2(0.5, 0.5)) * spread
		_stars.append(point)
		_brightness.append(random.randf_range(0.28, 0.90))
		_radii.append(0.55 + pow(random.randf(), 1.65) * 1.30)
	resized.connect(queue_redraw)
	set_process(animated)

func _process(delta: float) -> void:
	if is_visible_in_tree():
		_phase = fposmod(_phase + delta * 0.025, TAU)
		queue_redraw()

func _draw() -> void:
	var area := Rect2(Vector2.ZERO, size)
	draw_rect(area, Color("020714"))
	for index in _stars.size():
		var radius := _radii[index]
		var point := (_stars[index] * size).rotated(_phase) + size * 0.5
		if not area.grow(-radius * 2.4).has_point(point):
			continue
		var tint := Color("c5a8ff") if index % 7 == 0 else Color("a9dcff")
		tint.a = _brightness[index]
		draw_circle(point, radius, tint, true, -1.0, true)
		if radius > 1.65:
			tint.a *= 0.32
			var flare := radius * 2.4
			draw_line(point - Vector2(flare, 0.0), point + Vector2(flare, 0.0), tint, 0.6, true)
			draw_line(point - Vector2(0.0, flare), point + Vector2(0.0, flare), tint, 0.6, true)
