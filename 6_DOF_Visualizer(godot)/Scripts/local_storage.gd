## Saves small user settings and profile files without truncating the prior copy.
extends RefCounted

static func replace_text(path: String, contents: String) -> Error:
	var destination := ProjectSettings.globalize_path(path)
	var temporary := "%s.%d-%d.tmp" % [destination, OS.get_process_id(), Time.get_ticks_usec()]
	var file := FileAccess.open(temporary, FileAccess.WRITE)
	if file == null:
		return FileAccess.get_open_error()
	file.store_string(contents)
	file.flush()
	var error := file.get_error()
	file.close()
	if error == OK:
		error = DirAccess.rename_absolute(temporary, destination)
	if error != OK:
		DirAccess.remove_absolute(temporary)
	return error
