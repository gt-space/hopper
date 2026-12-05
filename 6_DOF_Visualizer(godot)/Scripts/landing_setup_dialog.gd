## VIS-05: “Define landing target and ellipse as mission setup geometry with an explicit location, positive semi-axes, and bearing.”
extends ConfirmationDialog

signal landing_configured(center_ne: Vector2, semi_axes: Vector2, bearing: float)

var _fields: Array[SpinBox] = []

func _ready() -> void:
	title = "Landing setup"
	ok_button_text = "Apply"
	dialog_autowrap = true
	dialog_hide_on_ok = false
	dialog_text = "A visual reference, not a landing prediction. Offsets are meters from launch. Bearing is clockwise from North."
	var form := GridContainer.new()
	form.columns = 2
	form.custom_minimum_size.x = 392.0
	form.add_theme_constant_override("h_separation", 12)
	form.add_theme_constant_override("v_separation", 6)
	add_child(form)
	_add_field(form, "Target North (m)", -100000.0, 100000.0, 0.0)
	_add_field(form, "Target East (m)", -100000.0, 100000.0, 0.0)
	_add_field(form, "Semi-major axis (m)", 0.1, 100000.0, 14.0)
	_add_field(form, "Semi-minor axis (m)", 0.1, 100000.0, 8.0)
	_add_field(form, "Bearing (°)", 0.0, 360.0, 90.0)
	confirmed.connect(_apply)

func _add_field(form: Container, caption: String, low: float, high: float, initial: float) -> void:
	var label := Label.new()
	label.text = caption
	form.add_child(label)
	var field := SpinBox.new()
	field.min_value = low
	field.max_value = high
	field.step = 0.1
	field.set_value_no_signal(initial)
	field.size_flags_horizontal = Control.SIZE_EXPAND_FILL
	form.add_child(field)
	_fields.append(field)

func _apply() -> void:
	var axes := Vector2(_fields[2].value, _fields[3].value)
	if axes.x < axes.y:
		dialog_text = "The semi-major axis must be at least as long as the semi-minor axis."
		return
	dialog_text = "A visual reference, not a landing prediction. Offsets are meters from launch. Bearing is clockwise from North."
	landing_configured.emit(Vector2(_fields[0].value, _fields[1].value), axes, _fields[4].value)
	hide()
