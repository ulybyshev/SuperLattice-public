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
	
	inline complex_template<T>&
    operator=(const complex_template<T>& other) noexcept
    {
        re = other.re;
        im = other.im;
        return *this;
    }
	inline complex_template<T>&
    operator=(const T& other) noexcept
    {
        re = other;
        im = 0.0;
        return *this;
    }

	inline bool operator ==(const  complex_template<T>& A) noexcept
	{
		if ( re==A.re &&  im==A.im)
			return true;
		else
			return false;
	}
	inline complex_template<T> operator-() noexcept
	{
		return complex_template<T>(-re,-im);
	}

	inline complex_template<T> operator~() noexcept
	{
		return complex_template<T> (re,-im);
	}
	inline complex_template<T> operator +(const complex_template<T>& A) noexcept
	{
		return complex_template<T>( re+A.re, im+A.im);
	}

	inline complex_template<T> operator -(const complex_template<T>& A) noexcept
	{
		return complex_template<T>( re-A.re, im-A.im);
	}

	inline complex_template<T> operator *(const complex_template<T>& A)noexcept
	{
		return complex_template<T>( re*A.re- im*A.im, re*A.im+ im*A.re);
	}

	inline complex_template<T> operator /(const complex_template<T>& A) noexcept
	{
		return complex_template<T>(( re*A.re+ im*A.im)/(A.re*A.re+A.im*A.im),(- re*A.im+ im*A.re)/(A.re*A.re+A.im*A.im));
	}


	friend inline complex_template<T> operator +(T par,const complex_template<T>& A) noexcept
	{
	return complex_template<T>(par+A.re,A.im);
	}
	
	friend inline  complex_template<T> operator -(T par,const complex_template<T>& A) noexcept
	{
		return complex_template<T>(par-A.re,-A.im);
	}
	friend inline  complex_template<T> operator *(T par,const complex_template<T>& A) noexcept
	{
	return complex_template<T>(par*A.re,par*A.im);
	}
	friend  inline complex_template<T> operator /(T par,const complex_template<T>& A) noexcept
	{
		return complex_template<T>((par*A.re)/(A.re*A.re+A.im*A.im),(-par*A.im)/(A.re*A.re+A.im*A.im));
	}
	friend inline  complex_template<T> operator +(const complex_template<T>& A,T par) noexcept
	{
		return complex_template<T>(par+A.re,A.im);
	}
	
	
	friend  inline complex_template<T> operator -(const complex_template<T>& A,T par) noexcept
	{
		return complex_template<T>(A.re-par,A.im);
	}

	friend  inline complex_template<T> operator *(const complex_template<T>& A,T par) noexcept
	{
		return complex_template<T>(par*A.re,par*A.im);
	}

	friend  inline complex_template<T> operator /(const complex_template<T>& A,T par) noexcept
	{
		return complex_template<T>(A.re/par,A.im/par);
	}
};

using complex = complex_template<double>;


template <typename T>
inline complex_template<T>exp(const complex_template<T>& x)
{
 	T s, c;
    __builtin_sincos(x.im, &s, &c);   // one call instead of sin+cos

    T er = std::exp(x.re);

    return complex_template<T>(er * c, er * s);
}

template <typename T>
inline T fabs(const complex_template<T>& A)
{
	return sqrt(A.re*A.re+A.im*A.im);
}

template <typename T>
inline T fabs2(const complex_template<T>& A)
{
	return A.re*A.re+A.im*A.im;
}

template <typename T>
inline T real(const complex_template<T>& A)
{
  return A.re;
}

template <typename T>//result is between -pi and pi
inline T phase (const complex_template<T>& A)
{
    T result=0.0;
	result=atan2(A.im, A.re);
    if(result!=result)
		result=0.0;
    return result;
}

template <typename T>
inline complex_template<T> sqrt_c (const T& A)
{
		if(A>0.0)
			return complex_template<T>(sqrt(A),0.0);
		else
			return complex_template<T>(0.0,sqrt(-A));
}


template <typename T>
inline complex_template<T> log (const complex_template<T>& A)
{
	return	complex_template<T>(0.5*log(fabs2(A)), phase(A));
}



#endif