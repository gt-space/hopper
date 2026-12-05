## Stores appearance and live connection preferences. Owned by Main rather than autoloaded.
extends Node

signal changed(colors: Dictionary)
signal save_completed(success: bool)

const LocalStorage = preload("res://Scripts/local_storage.gd")
const Live = preload("res://Scripts/live_session.gd")
const DEFAULT_LIVE := {"address": Live.DEFAULT_ADDRESS, "port": Live.DEFAULT_PORT,
	"stale_seconds": Live.DEFAULT_STALE_SECONDS, "archive_directory": ""}

const DEFAULT_COLORS := {
	"ui_base": Color("062e49"),
	"ui_highlight": Color("66cbed"),
	"trace": Color("58d6ff"),
	"reference": Color("ffcf5c"),
	"projection": Color("ff334f"),
	"landing": Color("f2b84b"),
	"uncertainty": Color("bd8cff"),
	"cg": Color("56e0ff"),
	"cp": Color("ffcf5c"),
	"thrust": Color("ff7b38"),
	"velocity": Color("57e389"),
	"propellant": Color("36a8ff"),
	"oxidizer": Color("70e090"),
	"rcs": Color("66d9ff"),
}

const OVERLAY_PRESETS := {
	"high_contrast": {
		"trace": Color("00e5ff"), "reference": Color("ffe600"),
		"projection": Color("ff2b63"), "landing": Color("ff8c00"), "uncertainty": Color("b15cff"),
		"cg": Color("00e5ff"), "cp": Color("ffe600"), "thrust": Color("ff6b00"),
		"velocity": Color("65ff7a"), "propellant": Color("2d9cff"), "oxidizer": Color("65ff7a"),
		"rcs": Color("66eaff"),
	},
	"monochrome": {
		"trace": Color("d7e4ec"), "reference": Color("b6c5cf"),
		"projection": Color("ffffff"), "landing": Color("e6e6e6"), "uncertainty": Color("96a6b2"),
		"cg": Color("e8eef2"), "cp": Color("d0d8de"), "thrust": Color("ffffff"),
		"velocity": Color("b9c8d1"), "propellant": Color("a8b8c2"), "oxidizer": Color("c7d3da"),
		"rcs": Color("e8eef2"),
	},
}

var colors: Dictionary = DEFAULT_COLORS.duplicate(true)
var live_preferences: Dictionary = DEFAULT_LIVE.duplicate(true)
var _path: String

func _init(data_root: String = "user://") -> void:
	_path = data_root.path_join("settings.cfg")

func load_from_disk() -> void:
	colors = DEFAULT_COLORS.duplicate(true)
	live_preferences = DEFAULT_LIVE.duplicate(true)
	var config := ConfigFile.new()
	if config.load(_path) == OK:
		for key in DEFAULT_COLORS:
			var value: Variant = config.get_value("appearance", key, DEFAULT_COLORS[key])
			if value is Color:
				colors[key] = Color(value, 1.0)
		# Older settings had one color control shared by both tanks.
		if not config.has_section_key("appearance", "oxidizer") and colors["propellant"] != DEFAULT_COLORS["propellant"]:
			colors["oxidizer"] = colors["propellant"]
		var address: Variant = config.get_value("live", "address", DEFAULT_LIVE["address"])
		var port: Variant = config.get_value("live", "port", DEFAULT_LIVE["port"])
		var stale: Variant = config.get_value("live", "stale_seconds", DEFAULT_LIVE["stale_seconds"])
		var folder: Variant = config.get_value("live", "archive_directory", DEFAULT_LIVE["archive_directory"])
		if address is String and (address == "*" or address.is_valid_ip_address()):
			live_preferences["address"] = address
		if port is int and port >= 1 and port <= 65535:
			live_preferences["port"] = port
		if (stale is int or stale is float) and is_finite(float(stale)) and stale >= 0.1 and stale <= 120.0:
			live_preferences["stale_seconds"] = float(stale)
		if folder is String and Live.valid_archive_directory(folder):
			live_preferences["archive_directory"] = folder
	changed.emit(snapshot())

## CFG-04: “Keep cosmetic defaults, archive location, and live listener preferences in application settings.”
func save_live_preferences(address: String, port: int, stale: float, directory: String) -> bool:
	if not live_preferences_error(address, port, stale, directory).is_empty():
		return false
	var previous := live_preferences
	live_preferences = {"address": address, "port": port, "stale_seconds": stale, "archive_directory": directory}
	if _store_configuration():
		return true
	live_preferences = previous
	return false

static func live_preferences_error(address: String, port: int, stale: float, directory: String) -> String:
	if address != "*" and not address.is_valid_ip_address():
		return "Enter a local IPv4 or IPv6 address, or * for all interfaces."
	if port < 1 or port > 65535:
		return "Enter a UDP port between 1 and 65535."
	if not is_finite(stale) or stale < 0.1 or stale > 120.0:
		return "Enter a stale threshold between 0.1 and 120 seconds."
	if not Live.valid_archive_directory(directory):
		return "Enter an absolute archive directory, or leave it blank for user://Archives."
	return ""

func set_color(key: String, color: Color) -> void:
	if not DEFAULT_COLORS.has(key):
		return
	colors[key] = Color(color, 1.0)
	_publish()

func apply_overlay_preset(preset: String) -> void:
	if preset != "default" and not OVERLAY_PRESETS.has(preset):
		return
	var palette: Dictionary = OVERLAY_PRESETS.get(preset, DEFAULT_COLORS)
	for key in palette:
		if key != "ui_base" and key != "ui_highlight":
			colors[key] = palette[key]
	_publish()

func snapshot() -> Dictionary:
	return colors.duplicate(true)

func apply_controls(root: Node) -> void:
	var base: Color = colors["ui_base"]
	var highlight: Color = colors["ui_highlight"]
	_style_controls(root, base, highlight)

func _style_controls(root: Node, base: Color, highlight: Color) -> void:
	for child in root.get_children():
		if child is Button and not child is CheckButton:
			var button := child as Button
			button.add_theme_stylebox_override("normal", _button_style(highlight, base))
			button.add_theme_stylebox_override("hover", _button_style(base.lightened(0.10), highlight))
			button.add_theme_stylebox_override("pressed", _button_style(base, highlight))
			button.add_theme_stylebox_override("disabled", _button_style(base.darkened(0.16), base.darkened(0.24)))
			button.add_theme_color_override("font_color", text_on(highlight))
			button.add_theme_color_override("font_hover_color", text_on(base.lightened(0.10)))
			button.add_theme_color_override("font_pressed_color", text_on(base))
			button.add_theme_color_override("font_disabled_color", Color("7290a0"))
		elif child is PanelContainer:
			var panel := child as PanelContainer
			panel.add_theme_stylebox_override("panel", _panel_style(base, highlight))
		elif child is LineEdit:
			child.add_theme_color_override("font_color", Color("e9f7ff"))
			child.add_theme_color_override("font_placeholder_color", Color("9bb8c8"))
		_style_controls(child, base, highlight)

func _publish() -> void:
	save_completed.emit(_store_configuration())
	changed.emit(snapshot())

func _store_configuration() -> bool:
	var config := ConfigFile.new()
	config.load(_path) # Preserve settings sections owned by other pages.
	for key in colors:
		config.set_value("appearance", key, colors[key])
	for key in live_preferences:
		config.set_value("live", key, live_preferences[key])
	return LocalStorage.replace_text(_path, config.encode_to_text()) == OK

static func text_on(background: Color) -> Color:
	return Color("041420") if background.srgb_to_linear().get_luminance() > 0.19 else Color.WHITE

func _button_style(fill: Color, border: Color) -> StyleBoxFlat:
	var style := StyleBoxFlat.new()
	style.bg_color = fill
	style.border_color = border
	style.set_border_width_all(1)
	style.corner_radius_top_left = 6
	style.corner_radius_top_right = 6
	style.corner_radius_bottom_left = 6
	style.corner_radius_bottom_right = 6
	return style

func _panel_style(base: Color, highlight: Color) -> StyleBoxFlat:
	var style := StyleBoxFlat.new()
	style.bg_color = Color(base.darkened(0.46), 0.93)
	style.border_color = highlight.darkened(0.20)
	style.set_border_width_all(1)
	style.corner_radius_top_left = 9
	style.corner_radius_top_right = 9
	style.corner_radius_bottom_left = 9
	style.corner_radius_bottom_right = 9
	style.content_margin_left = 12
	style.content_margin_right = 12
	style.content_margin_top = 10
	style.content_margin_bottom = 10
	return style
