# OpticalInstrument.jl -- 光学仪器
# 参考: MIT 8.07 / Hecht

module OpticalInstrument
export polarizer_malus
export wave_plate_retardance
export qwp_thickness
export hwp_thickness
export opl
export contrast_visibility
export spectrometer_R
export fp_etalon_fsr
export fp_finesse
include("core.jl")
end
