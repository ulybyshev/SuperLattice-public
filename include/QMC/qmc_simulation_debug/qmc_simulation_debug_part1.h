complex log_det_before(0.0,0.0);
{
	complex log_det_prop_debug=propagators_for_update[0]->log_determinant();
	complex_square_dense_matrix GF0_debug(propagators_for_update[0]->size);
	LAT_QMC_current->get_fermionic_det(0)->debug_equal_time_GF(&GF0_debug, exponent_count[0], count_t);
	complex log_det_debug=GF0_debug.log_determinant();
	if(fabs(log_det_debug-log_det_prop_debug)> __DEBUG_ERROR_TOLERANCE)
	{
		fprintf(log_file, "DEBUG ERROR 0: count_t=%d  expN=%d  log_det_prop_debug=%.15le + I %.15le log_det_debug=%.15le + I %.15le\n", 
			count_t, exponent_count[0], log_det_prop_debug.re, log_det_prop_debug.im,  log_det_debug.re, log_det_debug.im);
		fflush(log_file);		
	}
	{
		complex_square_dense_matrix GF_minus(propagators_for_update[0]->size);
		matrix_minus(&GF_minus, &GF0_debug, propagators_for_update[0]);
		double upper_limit=GF_minus.largest_element();
		if(fabs(upper_limit)> __DEBUG_ERROR_TOLERANCE)
		{
			fprintf(log_file, "DEBUG ERROR 1: count_t=%d  expN=%d  upper_limit=%.15le\n", count_t, exponent_count[0], upper_limit);
			fflush(log_file);
		}
	}
	log_det_before=log_det_debug;
}
