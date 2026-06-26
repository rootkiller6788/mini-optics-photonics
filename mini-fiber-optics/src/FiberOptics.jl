# FiberOptics.jl -- 光纤光学
# 参考: MIT 8.07 / Agrawal

module FiberOptics
export NA_fiber
export V_parameter
export single_mode_cond
export num_modes_step
export cutoff_wavelength
export attenuation_coeff
export chromatic_disp_broadening
export nonlinear_length
export dispersion_length
export soliton_order
include("core.jl")
end
