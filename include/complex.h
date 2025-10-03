//stable 18
#ifndef   __MY_COMPLEX18
#define   __MY_COMPLEX18
#include <math.h>

#define __PI 3.141592653589793

template <typename T>
class complex_template
{
public:
	T re;
	T im;

	complex_template (T par1=0.0, T par2=0.0)
	{
		re=par1;
		im=par2;
	}
	
	complex_template<T> operator = (complex_template<T> A)
	{
		 re=A.re;
		 im=A.im;
		return complex_template<T>(re,im);
	}
	complex_template<T> operator = (T A)
	{
		 re=A;
		 im=0.0;
		return complex_template<T>(re,im);
	}

	bool operator ==(complex_template<T> A)
	{
		if ( re==A.re &&  im==A.im)
			return true;
		else
			return false;
	}
	complex_template<T> operator-()
	{
		return complex_template<T>(-re,-im);
	}

	complex_template<T> operator~()
	{
		return complex_template<T> (re,-im);
	}
	complex_template<T> operator +(complex_template<T> A)
	{
		return complex_template<T>( re+A.re, im+A.im);
	}

	complex_template<T> operator -(complex_template<T> A)
	{
		return complex_template<T>( re-A.re, im-A.im);
	}

	complex_template<T> operator *(complex_template<T> A)
	{
		return complex_template<T>( re*A.re- im*A.im, re*A.im+ im*A.re);
	}

	complex_template<T> operator /(complex_template<T> A)
	{
		return complex_template<T>(( re*A.re+ im*A.im)/(A.re*A.re+A.im*A.im),(- re*A.im+ im*A.re)/(A.re*A.re+A.im*A.im));
	}


	friend complex_template<T> operator +(T par,complex_template<T> A)
	{
	return complex_template<T>(par+A.re,A.im);
	}
	
	friend complex_template<T> operator -(T par,complex_template<T> A)
	{
		return complex_template<T>(par-A.re,-A.im);
	}
	friend complex_template<T> operator *(T par,complex_template<T> A)
	{
	return complex_template<T>(par*A.re,par*A.im);
	}
	friend complex_template<T> operator /(T par,complex_template<T> A)
	{
		return complex_template<T>((par*A.re)/(A.re*A.re+A.im*A.im),(-par*A.im)/(A.re*A.re+A.im*A.im));
	}
	friend complex_template<T> operator +(complex_template<T> A,T par)
	{
		return complex_template<T>(par+A.re,A.im);
	}
	
	
	friend complex_template<T> operator -(complex_template<T> A,T par)
	{
		return complex_template<T>(A.re-par,A.im);
	}

	friend complex_template<T> operator *(complex_template<T> A,T par)
	{
		return complex_template<T>(par*A.re,par*A.im);
	}

	friend complex_template<T> operator /(complex_template<T> A,T par)
	{
		return complex_template<T>(A.re/par,A.im/par);
	}
};

using complex = complex_template<double>;

template <typename T>
complex_template<T> exp(complex_template<T> x)
{
	return exp(x.re)*(cos(x.im)+sin(x.im)*complex_template<T>(0.0,1.0));
}

template <typename T>
T fabs(complex_template<T> A)
{
	return sqrt(A.re*A.re+A.im*A.im);
}

template <typename T>
T fabs2(complex_template<T> A)
{
	return A.re*A.re+A.im*A.im;
}

template <typename T>
T real(complex_template<T> A)
{
  return A.re;
}

template <typename T>
T phase (complex_template<T> A)
{
    T result=0.0;
    if(A.re>0)
    {
    	result=atan(A.im/A.re);
    }
    else
    {
	if(A.im>0)
	{
	    result=4.0*atan(1.0)+atan(A.im/A.re);
	}
	else
	{
	    result=-4.0*atan(1.0)+atan(A.im/A.re);
	}
    }
    if(result!=result)
	result=0.0;
    return result;
}

template <typename T>
complex_template<T> sqrt_c(T A)
{
		if(A>0.0)
			return complex_template<T>(sqrt(A),0.0);
		else
			return complex_template<T>(0.0,sqrt(-A));
}


#endif