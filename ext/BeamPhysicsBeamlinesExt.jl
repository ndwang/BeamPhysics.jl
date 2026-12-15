module BeamPhysicsBeamlinesExt

using BeamPhysics: FieldMesh, field_at_cartesian
import Beamlines

function (fm::FieldMesh)(x, y, s, t, ::Nothing=nothing)
    return field_at_cartesian(fm, (x, y, s); time=t, zero_outside=true)
end

end
