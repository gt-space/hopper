## LIVE-02: Show the saved UDP listener's status inline while keeping replacement explicit.
extends Control

signal replacement_approved
signal export_requested
signal canceled
signal settings_requested
signal retry_requested

var _background: ColorRect
var _status: Label
var _notice: Label
var _approve: Button
var _retry: Button

func _ready() -> void:
	set_anchors_and_offsets_preset(Control.PRESET_FULL_RECT)
	_background = ColorRect.new()
	_background.set_anchors_and_offsets_preset(Control.PRESET_FULL_RECT)
	add_child(_background)
	var center := CenterContainer.new()
	center.set_anchors_and_offsets_preset(Control.PRESET_FULL_RECT)
	add_child(center)
	var panel := PanelContainer.new()
	center.add_child(panel)
	resized.connect(_resize_panel.bind(panel))
	_resize_panel(panel)
	var content := VBoxContainer.new()
	content.add_theme_constant_override("separation", 14)
	panel.add_child(content)
	var heading := _add_label(content, "LIVE SESSION", 26)
	heading.name = "LiveSessionHeading"
	_add_label(content, "The current flight stays loaded until you approve replacement and valid telemetry arrives.", 15)
	_status = _add_label(content, "", 17)
	_status.name = "ListenerStatus"
	_notice = _add_label(content, "", 14)
	_notice.name = "SessionNotice"
	_notice.hide()

	var actions := HFlowContainer.new()
	actions.add_theme_constant_override("h_separation", 8)
	actions.add_theme_constant_override("v_separation", 8)
	content.add_child(actions)
	_approve = _add_button(actions, "Replace when data arrives", "ApproveLive", _approve_replacement)
	_retry = _add_button(actions, "Retry", "RetryLive", func(): retry_requested.emit())
	_add_button(actions, "Export CSV", "ExportFlight", func(): export_requested.emit())
	_add_button(actions, "Connection Settings", "ConnectionSettings", func(): settings_requested.emit())
	_add_button(actions, "Cancel", "CancelLive", func(): canceled.emit())
	_add_label(content, "Use a trusted network. The UDP listener does not authenticate senders.", 12)

func show_waiting(details: String) -> void:
	update_waiting(details)
	_status.remove_theme_color_override("font_color")
	show_notice("")
	_approve.disabled = false
	_approve.show()
	_retry.hide()

func update_waiting(details: String) -> void:
	if _status.text != details:
		_status.text = details

func show_failure(message: String) -> void:
	_status.text = message + "\nThe current flight has not changed."
	_status.add_theme_color_override("font_color", Color("ffb48f"))
	_approve.hide()
	_retry.show()

func show_notice(message: String) -> void:
	_notice.text = message
	_notice.visible = not message.is_empty()

func apply_presentation(base: Color) -> void:
	_background.color = base.darkened(0.68)

func _resize_panel(panel: PanelContainer) -> void:
	panel.custom_minimum_size.x = clampf(size.x - 40.0, 285.0, 600.0)

func _approve_replacement() -> void:
	_approve.disabled = true
	replacement_approved.emit()

func _add_label(parent: Container, text: String, font_size: int) -> Label:
	var label := Label.new()
	label.text = text
	label.add_theme_font_size_override("font_size", font_size)
	label.autowrap_mode = TextServer.AUTOWRAP_WORD_SMART
	parent.add_child(label)
	return label

func _add_button(parent: Container, text: String, button_name: String, action: Callable) -> Button:
	var button := Button.new()
	button.name = button_name
	button.text = text
	button.custom_minimum_size.y = 36.0
	button.pressed.connect(action)
	parent.add_child(button)
	return button
