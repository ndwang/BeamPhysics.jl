"""
    cartesian_to_cylindrical((x, y, z))

Convert a position to `(r, θ, z)`, with θ in radians. At r = 0, return θ = 0.
"""
@inline function cartesian_to_cylindrical((x, y, z))
    r = hypot(x, y)
    return (r, iszero(r) ? zero(r) : atan(y, x), z)
end

"""
    cylindrical_to_cartesian((r, θ, z))

Convert a cylindrical position to `(x, y, z)`. θ is in radians.
"""
@inline function cylindrical_to_cartesian((r, θ, z))
    s, c = sincos(θ)
    return (r*c, r*s, z)
end

"""
    cartesian_to_cylindrical_vector((Fx, Fy, Fz), θ)

Express Cartesian vector components in the cylindrical basis at azimuth θ in radians.
"""
@inline function cartesian_to_cylindrical_vector((Fx, Fy, Fz), θ)
    s, c = sincos(θ)
    return (c*Fx + s*Fy, -s*Fx + c*Fy, Fz)
end

"""
    cylindrical_to_cartesian_vector((Fr, Fθ, Fz), θ)

Express cylindrical vector components in the Cartesian basis at azimuth θ in radians.
"""
@inline function cylindrical_to_cartesian_vector((Fr, Fθ, Fz), θ)
    s, c = sincos(θ)
    return _rotate_cylindrical(Fr, Fθ, Fz, c, s)
end

@inline _rotate_cylindrical(Fr, Fθ, Fz, c, s) =
    (c*Fr - s*Fθ, s*Fr + c*Fθ, Fz)
