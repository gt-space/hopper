## DATA-01: “MATLAB exports and UDP JSON samples use the same field names, units, and signs.”
## DATA-03/04: Preserve numeric readings, represent missing fields separately, and keep legacy indices.
extends RefCounted

## MATLAB's A, B, C, D quaternion export is assumed scalar-first: [q0, q1, q2, q3].
enum Column {
	TIME, NORTH, EAST, UP, THRUST, Q0, Q1, Q2, Q3, FUEL_MASS, OX_MASS, CONTROL, CG_X, CG_Y, CG_Z, VN, VE, VD,
	TOTAL_MASS, OMEGA_X, OMEGA_Y, OMEGA_Z, CP_X, CP_Y, CP_Z, TVC_PITCH, TVC_YAW,
	THRUST_CMD, THRUST_REQ, THROTTLE_PCT, ACT_FORCE_X, ACT_FORCE_Y, ACT_FORCE_Z, ACT_MOMENT_X, ACT_MOMENT_Y, ACT_MOMENT_Z,
	WIND_FORCE_X, WIND_FORCE_Y, WIND_FORCE_Z, WIND_MOMENT_X, WIND_MOMENT_Y, WIND_MOMENT_Z,
	EST_NORTH, EST_EAST, EST_UP, COV_NN, COV_NE, COV_ND, COV_EE, COV_ED, COV_DD,
	FUEL_FILL_PCT, OX_FILL_PCT, BATTERY_VOLTAGE, BATTERY_PCT, COUNT,
}

const COLUMN_COUNT := Column.COUNT
const COMPAT_COLUMN_COUNT := 18
const LEGACY_EULER_COLUMN_COUNT := 17
const FIELD_NAMES := [
	"time", "north", "east", "up", "thrust", "q0", "q1", "q2", "q3", "fuel_mass", "ox_mass", "control", "cg_x", "cg_y", "cg_z", "vn", "ve", "vd",
	"total_mass", "omega_x", "omega_y", "omega_z", "cp_x", "cp_y", "cp_z", "tvc_pitch", "tvc_yaw",
	"thrust_cmd", "thrust_req", "throttle_pct", "act_force_x", "act_force_y", "act_force_z", "act_moment_x", "act_moment_y", "act_moment_z",
	"wind_force_x", "wind_force_y", "wind_force_z", "wind_moment_x", "wind_moment_y", "wind_moment_z",
	"estimated_north", "estimated_east", "estimated_up", "position_cov_nn", "position_cov_ne", "position_cov_nd", "position_cov_ee", "position_cov_ed", "position_cov_dd",
	"fuel_fill_pct", "ox_fill_pct", "battery_voltage", "battery_pct",
]
const DISPLAY_NAMES := [
	"Time", "North", "East", "Altitude Up", "Thrust", "Quaternion q0", "Quaternion q1", "Quaternion q2", "Quaternion q3", "Fuel mass", "Oxidizer mass", "Legacy control", "CG X", "CG Y", "CG Z", "Velocity North", "Velocity East", "Velocity Down",
	"Total mass", "Body rate X", "Body rate Y", "Body rate Z", "CP X", "CP Y", "CP Z", "Achieved TVC pitch", "Achieved TVC yaw",
	"Thrust command", "Thrust request", "Reported throttle", "Actuator force X", "Actuator force Y", "Actuator force Z", "Actuator moment X", "Actuator moment Y", "Actuator moment Z",
	"Wind force X", "Wind force Y", "Wind force Z", "Wind moment X", "Wind moment Y", "Wind moment Z",
	"Estimated North", "Estimated East", "Estimated Altitude", "Covariance NN", "Covariance NE", "Covariance ND", "Covariance EE", "Covariance ED", "Covariance DD",
	"Fuel volume fill", "Oxidizer volume fill", "Battery voltage", "Battery charge",
]
const UNITS := [
	"s", "m", "m", "m", "N", "", "", "", "", "kg", "kg", "", "m", "m", "m", "m/s", "m/s", "m/s",
	"kg", "rad/s", "rad/s", "rad/s", "m", "m", "m", "rad", "rad",
	"N", "N", "%", "N", "N", "N", "N·m", "N·m", "N·m",
	"N", "N", "N", "N·m", "N·m", "N·m",
	"m", "m", "m", "m²", "m²", "m²", "m²", "m²", "m²", "%", "%", "V", "%",
]
const GROUPS := [
	Vector2i(Column.NORTH, 3), Vector2i(Column.Q0, 4), Vector2i(Column.CG_X, 3), Vector2i(Column.VN, 3),
	Vector2i(Column.OMEGA_X, 3), Vector2i(Column.CP_X, 3), Vector2i(Column.TVC_PITCH, 2),
	Vector2i(Column.ACT_FORCE_X, 3), Vector2i(Column.ACT_MOMENT_X, 3), Vector2i(Column.WIND_FORCE_X, 3),
	Vector2i(Column.WIND_MOMENT_X, 3), Vector2i(Column.EST_NORTH, 3), Vector2i(Column.COV_NN, 6),
]
const HOLD_FIELDS := [Column.CONTROL, Column.THRUST_CMD, Column.THRUST_REQ, Column.THROTTLE_PCT]

static func empty_row() -> PackedFloat64Array:
	var row := PackedFloat64Array()
	row.resize(COLUMN_COUNT)
	row.fill(NAN)
	return row

static func from_compatibility(values: PackedFloat64Array) -> PackedFloat64Array:
	var row := empty_row()
	for index in mini(values.size(), COMPAT_COLUMN_COUNT):
		row[index] = values[index]
	return row

static func has_value(row: PackedFloat64Array, field: int) -> bool:
	return field >= 0 and field < row.size() and is_finite(row[field])

static func has_group(row: PackedFloat64Array, first: int, count: int) -> bool:
	for field in range(first, first + count):
		if not has_value(row, field):
			return false
	return true

static func has_attitude(row: PackedFloat64Array) -> bool:
	return has_group(row, Column.Q0, 4) and _quaternion_scale(row) > 0.0

static func normalized_rotation(row: PackedFloat64Array) -> Quaternion:
	# Scale in float64 before putting the coefficients in Godot's Quaternion.
	var magnitude := _quaternion_scale(row)
	return Quaternion(row[Column.Q1] / magnitude, row[Column.Q2] / magnitude,
		row[Column.Q3] / magnitude, row[Column.Q0] / magnitude).normalized()

static func _quaternion_scale(row: PackedFloat64Array) -> float:
	return maxf(maxf(absf(row[Column.Q0]), absf(row[Column.Q1])), maxf(absf(row[Column.Q2]), absf(row[Column.Q3])))

static func usable_field(row: PackedFloat64Array, field: int) -> bool:
	if not has_value(row, field):
		return false
	for group: Vector2i in GROUPS:
		if field >= group.x and field < group.x + group.y:
			return has_attitude(row) if group.x == Column.Q0 else has_group(row, group.x, group.y)
	return true

static func usable_sample(row: PackedFloat64Array) -> bool:
	if not has_value(row, Column.TIME) or row[Column.TIME] < 0.0:
		return false
	for field in range(1, row.size()):
		if usable_field(row, field):
			return true
	return false

static func display_name(index: int) -> String:
	return DISPLAY_NAMES[index] if index >= 0 and index < DISPLAY_NAMES.size() else "Unknown"

static func unit(index: int) -> String:
	return UNITS[index] if index >= 0 and index < UNITS.size() else ""

static func display_name_with_unit(index: int) -> String:
	var value_unit := unit(index)
	return "%s (%s)" % [display_name(index), value_unit] if not value_unit.is_empty() else display_name(index)
