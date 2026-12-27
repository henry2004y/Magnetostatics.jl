struct Vec3
    x::Float64
    y::Float64
    z::Float64
end

struct Vec3f
    x::Float32
    y::Float32
    z::Float32
end

@inline Base.:+(a::Vec3, b::Vec3) = Vec3(a.x + b.x, a.y + b.y, a.z + b.z)
@inline Base.:-(a::Vec3, b::Vec3) = Vec3(a.x - b.x, a.y - b.y, a.z - b.z)
@inline Base.:-(a::Vec3) = Vec3(-a.x, -a.y, -a.z)
@inline Base.:*(s::Float64, a::Vec3) = Vec3(s * a.x, s * a.y, s * a.z)
@inline Base.:*(a::Vec3, s::Float64) = Vec3(s * a.x, s * a.y, s * a.z)
@inline Base.:/(a::Vec3, s::Float64) = Vec3(a.x / s, a.y / s, a.z / s)

@inline vdot(a::Vec3, b::Vec3)::Float64 = a.x * b.x + a.y * b.y + a.z * b.z
@inline vnorm2(a::Vec3)::Float64 = a.x * a.x + a.y * a.y + a.z * a.z
@inline norm2(a::Vec3)::Float64 = vnorm2(a)
@inline vnorm(a::Vec3)::Float64 = sqrt(vnorm2(a))

@inline function vcross(a::Vec3, b::Vec3)::Vec3
    return Vec3(
        a.y * b.z - a.z * b.y,
        a.z * b.x - a.x * b.z,
        a.x * b.y - a.y * b.x,
    )
end

@inline function vnormalize(a::Vec3)::Vec3
    n = vnorm(a)
    n > 1.0e-18 || return Vec3(0.0, 0.0, 1.0)
    return a * inv(n)
end

@inline to_sv3(a::Vec3)::SVector{3, Float64} = SA[a.x, a.y, a.z]
@inline from_sv3(v::SVector{3, Float64})::Vec3 = Vec3(v[1], v[2], v[3])

macro _caught_error_msg(err)
    return quote
        let _e = $(esc(err))
            if _e isa Base.IOError
                _e.msg
            elseif _e isa SystemError
                _e.prefix
            elseif _e isa ArgumentError
                _m = _e.msg
                _m isa String ? _m : "Invalid argument"
            elseif _e isa InexactError
                "Numeric value out of range"
            elseif _e isa DomainError
                "Numeric domain error"
            elseif _e isa BoundsError
                "Index out of bounds"
            elseif _e isa ErrorException
                _m = _e.msg
                _m isa String ? _m : "Internal tool error"
            else
                "Internal tool error"
            end
        end
    end
end
