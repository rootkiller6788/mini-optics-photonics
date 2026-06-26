# NonlinearOptics.jl -- 非线性光学
# 参考: MIT 8.07 / Boyd

module NonlinearOptics
export shg_intensity
export phase_match_check
export kerr_index
export spm_phase
export critical_power_sf
export pockels_dn
include("core.jl")
end
