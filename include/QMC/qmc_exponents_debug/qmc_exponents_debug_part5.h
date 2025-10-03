		//for debug purposes
		if(fabs(current_field)>1.0e-5)
		{
			complex_square_dense_matrix res_m(matrix_for_update->size);
			res_m.set_zero();
			matrix_minus (&res_m, &product1,matrix_for_update);
			double res_compare=res_m.largest_element();
		}
		