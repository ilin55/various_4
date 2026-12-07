program main
USE Constants,          only : WP
USE EfficiencyFactors,  only : Read_Refractive_Index,Calculate_Q
implicit none
    call Read_Refractive_Index
    call Calculate_Q()
end program main