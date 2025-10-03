		{//for debug purposes:
			//check that GF_new*((1-delta)*GF_old + delta)=GF_old
			complex_square_dense_matrix A_in_exp(GF->size);
			complex_square_dense_matrix A_exp(GF->size);
			A_in_exp.set_zero();
			A_in_exp.set_element(m1, m2, M_element);
			A_in_exp.set_element(m2, m1, (~M_element));

			matrix_exp  (&A_exp, &A_in_exp, sigma);

			matrix_subtract_one (&A_exp);
			A_exp.invert_sign();
			complex_square_dense_matrix product1(GF->size);
			product1.set_zero();
			matrix_mult_matrix  (&product1, &A_exp,&GF_old, 1.0);
			A_exp.invert_sign();
			matrix_add_one (&A_exp);
			complex_square_dense_matrix res_m(GF->size);
			res_m.set_zero();
			matrix_plus (&res_m, &product1,&A_exp);
			complex_square_dense_matrix product2(GF->size);
			product2.set_zero();
			matrix_mult_matrix  (&product2,GF,&res_m, 1.0);

			matrix_minus (&res_m, &product2,&GF_old);
			double res_compare=res_m.largest_element();
		}