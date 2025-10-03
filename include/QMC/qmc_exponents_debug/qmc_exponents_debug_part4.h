		//for debug purposes
		complex_square_dense_matrix product1(matrix_for_update->size);
		if(fabs(current_field)>1.0e-5)
		{
			product1.set_zero();
			complex_square_dense_matrix A_in_exp(matrix_for_update->size);
			complex_square_dense_matrix A_exp(matrix_for_update->size);
			A_in_exp.set_zero();
			A_in_exp.set_element(m1, m2, M_element);
			A_in_exp.set_element(m2, m1, (~M_element));
			complex sigma=current_field*coefficient;
			matrix_exp  (&A_exp, &A_in_exp, sigma);
			matrix_mult_matrix  (&product1, &A_exp,matrix_for_update, 1.0);
		}