	{//for debug purposes
			complex sigma=coefficient*current_field;
			complex_square_dense_matrix A_in_exp(GF->size);
			A_in_exp.set_zero();
			A_in_exp.set_element(m1, m2, M_element);
			A_in_exp.set_element(m2, m1, (~M_element));

			complex_square_dense_matrix A_exp(GF->size);
			matrix_exp  (&A_exp, &A_in_exp, sigma);

			complex_square_dense_matrix A_exp1(GF->size);
			matrix_exp  (&A_exp1, &A_in_exp, -sigma);

			
			complex_square_dense_matrix product1(GF->size);
			product1.set_zero();
			matrix_mult_matrix  (&product1, &GF_old,&A_exp, 1.0);
		
			complex_square_dense_matrix product2(GF->size);
			product2.set_zero();
			matrix_mult_matrix  (&product2, &A_exp1,&product1, 1.0);

			complex_square_dense_matrix productC(GF->size);
			productC.set_zero();
			matrix_mult_matrix  (&productC, &A_exp1,&A_exp, 1.0);

			complex_square_dense_matrix res_m(GF->size);
			res_m.set_zero();

			matrix_minus (&res_m, &product2,GF);
			double res_compare=res_m.largest_element();
	}