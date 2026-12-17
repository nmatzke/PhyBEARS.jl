#######################################################
# Uppass code comparison
#######################################################


#######################################################
# Uppass.jl
#######################################################


function sum_Cijk_rates_Ds_inbounds_simd_FWD(Cijk_rates_sub_i, Cjik_rates_sub_j, tmp_u, tmp_uE, Ci_sub_j, Ck_sub_j; term1=Float64(0.0), term4=Float64(0.0))
		""" # Original:
    @inbounds @simd for it=1:length(Cijk_rates_sub_i)
    	term1 += Cijk_rates_sub_i[it]
    	term4 += Cijk_rates_sub_i[it] * (tmp_u[Ck_sub_i[it]] * tmp_uE[Cj_sub_i[it]] + tmp_u[Cj_sub_i[it]] * tmp_uE[Ck_sub_i[it]])
    end
		"""
    @inbounds @simd for it=1:length(Cijk_rates_sub_i)
    	term1 += Cijk_rates_sub_i[it]
    end

		# For a given "j", "it" goes through all the hits
    @inbounds @simd for it=1:length(Cjik_rates_sub_j)
#    	term4 += Cijk_rates_sub_i[it] * (tmp_u[Ck_sub_i[it]] * tmp_uE[Cj_sub_i[it]] + tmp_u[Cj_sub_i[it]] * tmp_uE[Ck_sub_i[it]])
    	term4 += Cjik_rates_sub_j[it] * (tmp_u[Ci_sub_j[it]] * tmp_uE[Ck_sub_j[it]] + tmp_u[Ck_sub_j[it]] * tmp_uE[Ck_sub_j[it]])
    	# Translation:
    	# (see calling function)    	
      end
    return term1, term4
end;

#######################################################
# Uppass_patched_bothpos.jl (from Claude via MVD)
#######################################################

function sum_Cijk_rates_Ds_inbounds_simd_FWD(Cijk_rates_sub_i, Cjik_rates_sub_j, tmp_u, tmp_uE, Ci_sub_j, Ck_sub_j; term1=Float64(0.0), term4=Float64(0.0))
		""" # Original:
    @inbounds @simd for it=1:length(Cijk_rates_sub_i)
    	term1 += Cijk_rates_sub_i[it]
    	term4 += Cijk_rates_sub_i[it] * (tmp_u[Ck_sub_i[it]] * tmp_uE[Cj_sub_i[it]] + tmp_u[Cj_sub_i[it]] * tmp_uE[Ck_sub_i[it]])
    end
		"""
    @inbounds @simd for it=1:length(Cijk_rates_sub_i)
    	term1 += Cijk_rates_sub_i[it]
    end

		# For a given "j", "it" goes through all the hits
    @inbounds @simd for it=1:length(Cjik_rates_sub_j)
#    	term4 += Cijk_rates_sub_i[it] * (tmp_u[Ck_sub_i[it]] * tmp_uE[Cj_sub_i[it]] + tmp_u[Cj_sub_i[it]] * tmp_uE[Ck_sub_i[it]])
    	term4 += Cjik_rates_sub_j[it] * (tmp_u[Ci_sub_j[it]] * tmp_uE[Ck_sub_j[it]])
    end
    return term1, term4
end;
