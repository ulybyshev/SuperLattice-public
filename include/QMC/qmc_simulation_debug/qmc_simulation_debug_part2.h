if(exponent_count[0]!=LAT_QMC_current->get_fermionic_det(0)->get_number_exponents(current_field_type))
{
	complex_square_dense_matrix GF0_debug(propagators_for_update[0]->size);
	LAT_QMC_current->get_fermionic_det(0)->debug_equal_time_GF(&GF0_debug, exponent_count[0], count_t);
	complex log_det_debug=GF0_debug.log_determinant();
	{
		complex_square_dense_matrix GF_minus(propagators_for_update[0]->size);
		matrix_minus(&GF_minus, &GF0_debug, propagators_for_update[0]);
		double upper_limit=GF_minus.largest_element();
		if(fabs(upper_limit)> __DEBUG_ERROR_TOLERANCE)
		{
			fprintf(log_file, "DEBUG ERROR 2(accepted branch): count_t=%d  expN=%d upper_limit=%.15le\n", 
				count_t, exponent_count[0],upper_limit);
			fflush(log_file);		
		}
	}
	complex delta=log_det_before-log_det_debug;
	complex R_det_delta=exp(delta) - R_det_debug;
	if(fabs(R_det_delta)> __DEBUG_ERROR_TOLERANCE)
	{
		fprintf(log_file, "DEBUG ERROR 3(accepted branch): count_t=%d  expN=%d delta=%.15le + I %.15le  R_det_delta=%.15le + I %.15le\n", 
			count_t, exponent_count[0],delta.re, delta.im , R_det_delta.re, R_det_delta.im);
		fflush(log_file);		
	}
}
