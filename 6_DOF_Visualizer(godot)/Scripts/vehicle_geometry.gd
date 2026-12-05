## Mesh measurements in the parent frame, including imported node transforms.
extends RefCounted

static func bounds(node: Node, parent_transform := Transform3D.IDENTITY) -> AABB:
	var transform := parent_transform
	if node is Node3D:
		transform *= node.transform
	var result := AABB()
	if node is MeshInstance3D and node.mesh != null:
		result = transform * node.mesh.get_aabb()
	for child in node.get_children():
		var child_bounds := bounds(child, transform)
		if child_bounds.has_surface():
			result = result.merge(child_bounds) if result.has_surface() else child_bounds
	return result


## The turntable has its own axis and display scale. It never changes the profile.
static func turntable(model: Node3D, diameter: float) -> Node3D:
	var measured := bounds(model)
	var extent := maxf(measured.size.y, Vector2(measured.size.x, measured.size.z).length())
	var pivot := Node3D.new()
	model.position -= measured.get_center()
	pivot.add_child(model)
	pivot.scale = Vector3.ONE * (diameter / maxf(extent, 0.0001))
	return pivot
