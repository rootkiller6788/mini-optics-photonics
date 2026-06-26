# GeometricalOptics.jl -- 几何光学
# 参考: MIT 8.07 / Hecht Ch.5-6

module GeometricalOptics
export snell_law
export crit_angle
export brewster_angle
export lens_maker
export thin_lens_eq
export magnification
export f_number
export NA_num
export rayleigh_criterion
export tel_magnification
include("core.jl")
end
