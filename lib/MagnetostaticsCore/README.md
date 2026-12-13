# MagnetostaticsCore.jl

Lightweight, pure-Julia core package for analytical magnetostatic and inductive
electromagnetic fields with zero heavy solver dependencies (`LinearAlgebra`,
`StaticArrays`, and `PrecompileTools` only).

Provides:
- Abstract base types (`AbstractMagneticField`, `AbstractCurrentSource`, `AbstractSolver`)
- Time-aware evaluation contract (`field(r)`, `field(r, t)`, `MagnetostaticsCore.at`)
  and scalar broadcasting (`field.(rs)`, `field.(rs, ts)`); fields evaluate Cartesian
  positions and return Cartesian **B** in their own units without unit conversion
- Field algebra (`NullField`, `CompositeField`, `ScaledField`, `TransformedField`,
  `translate_field`, `rotate_field`)
- Analytical primitives supporting both SI (`μ₀ / 4π`) and normalized code units (`k`):
  `UniformField`, `Dipole`, `LineDipole2D`, `InfiniteWire`, `WireSegment`,
  `CurrentLoop`, `CurrentLoopAnalytic`, `ToroidalField`, and
  zero-allocation `SphericalHarmonicField` (with optional radial clamping `clamp_r`).
