## CFG-04: “Keep cosmetic defaults, archive location, and live listener preferences in application settings.”
extends VBoxContainer

const Settings = preload("res://Scripts/presentation_settings.gd")

var _settings: Settings
var _address: LineEdit
var _port: LineEdit
var _stale_after: LineEdit
var _archive: LineEdit
var _status: Label

func configure(settings: Settings) -> void:
	_settings = settings

func _ready() -> void:
	add_theme_constant_override("separation", 14)
	var heading := Label.new()
	heading.text = "LIVE CONNECTION"
	heading.add_theme_font_size_override("font_size", 20)
	add_child(heading)
	var help := Label.new()
	help.text = "Save these settings before starting a Live Session. The listener receives UDP JSON on the local address and port below."
	help.autowrap_mode = TextServer.AUTOWRAP_WORD_SMART
	add_child(help)

	var form := GridContainer.new()
	form.columns = 2
	form.add_theme_constant_override("h_separation", 16)
	form.add_theme_constant_override("v_separation", 10)
	add_child(form)
	_address = _add_field(form, "Local interface", "LocalInterface", "Use 127.0.0.1 for local tests. For a trusted LAN, enter this computer's local IP. * listens on all interfaces.")
	_port = _add_field(form, "UDP port", "UdpPort", "Enter a whole number from 1 to 65535.")
	_stale_after = _add_field(form, "Stale after (s)", "StaleSeconds", "Seconds without accepted telemetry before the status shows STALE.")
	_archive = _add_field(form, "Archive directory", "ArchiveDirectory", "Enter an absolute directory to save each capture. Leave blank for the default.")
	_archive.placeholder_text = "Default: user://Archives"

	var preferences := _settings.live_preferences
	_address.text = preferences["address"]
	_port.text = str(preferences["port"])
	_stale_after.text = str(preferences["stale_seconds"])
	_archive.text = preferences["archive_directory"]

	var save := Button.new()
	save.name = "SaveLiveSettings"
	save.text = "Save live settings"
	save.custom_minimum_size = Vector2(160.0, 38.0)
	save.size_flags_horizontal = Control.SIZE_SHRINK_BEGIN
	save.pressed.connect(_save_preferences)
	add_child(save)
	_status = Label.new()
	_status.name = "LiveSettingsStatus"
	_status.autowrap_mode = TextServer.AUTOWRAP_WORD_SMART
	add_child(_status)

func _add_field(form: GridContainer, caption: String, field_name: String, help: String) -> LineEdit:
	var label := Label.new()
	label.text = caption
	label.tooltip_text = help
	form.add_child(label)
	var field := LineEdit.new()
	field.name = field_name
	field.custom_minimum_size.x = 210.0
	field.size_flags_horizontal = Control.SIZE_EXPAND_FILL
	field.tooltip_text = help
	form.add_child(field)
	return field

func _save_preferences() -> void:
	var address := _address.text.strip_edges()
	var port_text := _port.text.strip_edges()
	var stale_text := _stale_after.text.strip_edges()
	var directory := _archive.text.strip_edges()
	if not port_text.is_valid_int():
		_show_status("Enter the UDP port as a whole number.", false)
		return
	if not stale_text.is_valid_float():
		_show_status("Enter the stale threshold in seconds.", false)
		return
	var port := port_text.to_int()
	var stale_after := stale_text.to_float()
	var error := Settings.live_preferences_error(address, port, stale_after, directory)
	if not error.is_empty():
		_show_status(error, false)
	elif _settings.save_live_preferences(address, port, stale_after, directory):
		_show_status("Live settings saved. They will apply the next time you start a session.", true)
	else:
		_show_status("Could not save live settings. The previously saved values are still in use.", false)

func _show_status(message: String, success: bool) -> void:
	_status.text = message
	_status.add_theme_color_override("font_color", Color("a4ebd0") if success else Color("ffb48f"))
