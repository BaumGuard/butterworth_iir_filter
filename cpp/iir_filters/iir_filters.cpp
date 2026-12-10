#include "iir_filters.h"

#include <cstring>
#include <cstdio>


/*----------------------------------------------------------------------------*/


// UTILS

/*
Expand a polynomial and thereby calculate its coefficients

The function assumes a polynomial for 'poly' in the following form
    (z+n0)(z+n1)(z+n2)...
and transforms the polynomial into this form:
    az³ + bz² + cz + d

Args:
 - poly     : The coefficients n0, n1, n2... of a polynomial of this form:
              (z+n0)(z+n1)(z+n2)...
 - exp_poly : Pointer to the array into which thepolynomial coefficients
              a, b, c, d... of the extended polynomial az³ + bz² + cz + d
              should be written
              The length of the array must be degree+1
 - degree   : Degree of the polynomial
*/
void expand_polynomial( std::complex<double>* poly, std::complex<double>* exp_poly, int degree ) {
    // The coefficients of the partially expanded polynomial
    // (left side of the multiplication)
    std::complex<double>* left_poly = new std::complex<double>[degree+1];

    // Next factor to multiply left_poly with
    // (right side of the multiplication)
    // The second entry is always 1 (corresponding to the coefficient of z)
    std::complex<double> right_poly[2];


    left_poly[0]  = poly[0];
    left_poly[1]  = 1.0;
    right_poly[1] = 1.0;

    // Length of the partially expanded polynomial
    int left_len = 2;

    for( int i = 1; i < degree; i++ ) {
        // Reset the coefficients of the expanded polynomial to 0
        for( int j = 0; j <= degree; j++ ) {
            exp_poly[j] = 0.0;
        }

        // Get next polynomial coefficient from the right side
        right_poly[0] = poly[i];

        // Multiply the left polynomial with the right polynomial
        for( int j = 0; j < left_len; j++ ) {
            for( int k = 0; k < 2; k++ ) {
                exp_poly[j+k] += left_poly[j] * right_poly[k];
            }
        }

        // In every polynomial multiplication the degreee of the partially
        // expanded polynomial increases by 1
        left_len++;

        // The expanded polynomial becomes the new left partially expanded
        // polynomial for the next polynomial multiplication
        for( int j = 0; j < left_len; j++ ) {
            left_poly[j] = exp_poly[j];
        }
    }

    delete[] left_poly;
} /* expand_polynomial() */


/*
Convert an array of complex numbers to real numbers
by extracting the real part

Args:
 - src  : Source array of std::complex<double> values
 - dest : Destination array of real double values
 - n    : Length of the array
*/
void complex_to_real( std::complex<double>* src, double* dest, int n ) {
    for( int i = 0; i < n; i++ ) {
        dest[i] = src[i].real();
    }
} /* complex_to_real() */


/*
Create a string representation of a complex number
WARNING: This function does not check buffer sizes!
         Use an array length of 32 or 64 or a larger one if you want
         to deal with huge numbers.

Args:
 - z    : A complex number
 - str  : Pointer to the char array in which the string representation
          should be stored
*/
void complex_to_string( std::complex<double> z, char* str ) {
    double re = z.real();
    double im = z.imag();

    if( re == 0.0 && im == 0.0 ) {
        str[0] = '0';
        return;
    }

    if( re == 0.0 && im != 0.0 ) {
        if( fmod(im, 1.0) == 0.0 ) {
            sprintf( str, "%di", (int)im );
        }
        else {
            sprintf( str, "%fi", im );
        }
        return;
    }

    int n_chars = 0;

    if( re != 0.0 ) {
        if( fmod(re, 1.0) == 0.0 ) {
            n_chars = sprintf( str, "%d", (int)re );
        }
        else {
            n_chars = sprintf( str, "%f", re );
        }
    }

    str[n_chars] = ' ';
    n_chars++;

    if( im == 0.0 ) {
        return;
    }

    if( im < 0.0 ) {
        str[n_chars] = '-';
    }
    else {
        str[n_chars] = '+';
    }

    n_chars++;
    str[n_chars] = ' ';
    n_chars++;

    im = fabs( im );

    if( fmod(im, 1.0) == 0.0 ) {
        n_chars += sprintf( &str[n_chars], "%d", (int)im );
    }
    else {
        n_chars += sprintf( &str[n_chars], "%f", im );
    }

    str[n_chars] = 'i';
} /* complex_to_string() */



/*
Print a frequency in Hz, kHz or MHz

Args:
 - freq     : Frequency in Hz
 - newline  : Print a new line character at the end
*/
void print_frequency( double freq, bool newline ) {
    double new_freq;
    if( freq < 1000.0 ) {
        new_freq = freq;
    }
    else if( freq >= 1000.0 && freq < 1000000.0 ) {
        new_freq = freq / 1000.0;
    }
    else if( freq >= 1000000.0 && freq < 1000000000.0 ) {
        new_freq = freq / 1000000.0;
    }

    if( fmod(new_freq, 1.0) == 0.0 ) {
        if( freq < 1000.0 ) {
            printf( "% 4d Hz", (int)freq );
        }
        else if( freq >= 1000.0 && freq < 1000000.0 ) {
            printf( "% 4d kHz", (int)(freq/1000.0) );
        }
        else if( freq >= 1000000.0 && freq < 1000000000.0 ) {
            printf( "% 4d MHz", (int)(freq/1000000.0) );
        }
    }
    else {
        if( freq < 1000.0 ) {
            printf( "%.3f Hz", freq );
        }
        else if( freq >= 1000.0 && freq < 1000000.0 ) {
            printf( "%.3f kHz", (freq/1000.0) );
        }
        else if( freq >= 1000000.0 && freq < 1000000000.0 ) {
            printf( "%.3f MHz", (freq/1000000.0) );
        }
    }

    if( newline ) {
        printf( "\n" );
    }
} /* print_frequency() */


/*----------------------------------------------------------------------------*/

// FILTER IMPLEMENTATIONS


ButterworthLowpass::ButterworthLowpass( double fc, double fs, int degree ) {
    if( fc >= fs/2.0 ) {
        throw( FILTERGEN__CUTOFF_FREQ_TOO_HIGH );
    }
    if( fc < 0.0 || fs < 0.0 ) {
        throw( FILTERGEN__NEGATIVE_FREQ );
    }
    if( degree < 2 ) {
        throw( FILTERGEN__INVALID_DEGREE );
    }

    cutoff_freq = fc;
    sample_freq = fs;

    a = new double[degree+1];
    b = new double[degree+1];
    this->degree = degree;

    x = new double[degree+1];
    y = new double[degree+1];

    z_poles = new std::complex<double>[degree];
    zeros   = new std::complex<double>[degree];


    // Frequency prewarping
    double Fc = fs / M_PI * tan( M_PI * fc / fs );
    double wc = 2.0 * M_PI * Fc;

    // Calculate the poles in the s plane and convert them to the z plane
    for( int k = 0; k < degree; k++ ) {
        double theta = (M_PI + 2.0*M_PI*k) / (2.0 * degree) + M_PI/2.0;
        std::complex<double> s_pole = wc * exp( std::complex<double>(0.0, theta) );

        // The minus in front prepares the pole for the polynomial
        // expansion in which a part of the polynomial is like (z - pole)
        z_poles[k] = -(1.0 + s_pole/(2.0*fs)) / (1.0 - s_pole/(2.0*fs));
    }

    // Calculate the unnormalized numerator coefficients (b coefficients)
    // similar to the Pascal's triangle
    for( int i = 0; i < degree; i++ ) {
        zeros[i] = 1.0;
    }
    std::complex<double> b_coeffs_complex[degree+1];
    expand_polynomial( zeros, b_coeffs_complex, degree );

    // Calculate the numerator coefficients (a coefficients)
    std::complex<double> a_coeffs_complex[degree+1];
    expand_polynomial( z_poles, a_coeffs_complex, degree );

    double a_coeffs[degree+1], b_coeffs[degree+1];
    complex_to_real( a_coeffs_complex, a_coeffs, degree+1 );
    complex_to_real( b_coeffs_complex, b_coeffs, degree+1 );

    // Determine the gain normalization factor
    double a_sum = 0.0, b_sum = 0.0;
    for( int i = 0; i <= degree; i++ ) {
        a_sum += a_coeffs[i];
        b_sum += b_coeffs[i];
    }

    double gain_normalization = a_sum / b_sum;

    // Normalize the numerator (b) coefficients and turn around their order
    // to map e.g. z^0 to z^-2 and z^1 to z^-1
    for( int i = 0; i <= degree; i++ ) {
        b_coeffs[i] *= gain_normalization;

        a[degree-i] = a_coeffs[i];
        b[degree-i] = b_coeffs[i];
    }
} /* ButterworthLowpass::ButterworthLowpass() */

void ButterworthLowpass::run_filter( double* input, double* output, int buf_size ) {
    for( int i = 0; i < buf_size; i++ ) {
        for( int j = degree; j >= 1 ; j-- ) {
            x[j] = x[j-1];
            y[j] = y[j-1];
        }

        x[0] = input[i];
        y[0] = 0.0;

        for( int j = 0; j <= degree; j++ ) {
            y[0] += b[j] * x[j];
        }
        for( int j = 1; j <= degree; j++ ) {
            y[0] -= a[j] * y[j];
        }

        output[i] = y[0];
    }
} /* ButterworthLowpass::run_filter() */

void ButterworthLowpass::print_filter( void ) {
    printf( "-------------------------------------------\n" );
    printf( "BUTTERWORTH LOW PASS FILTER " );

    printf( "(Degree=%d)\n", degree );

    printf( "  Cutoff Frequency   : " );
    print_frequency( cutoff_freq, true );
    printf( "  Sampling Frequency : " );
    print_frequency( sample_freq, true );
    printf( "\n" );

    printf( "Poles (z plane)\n" );
    char complex_string[64];
    for( int i = 0; i < degree; i++ ) {
        memset( complex_string, 0, 64 );
        complex_to_string( -z_poles[i], complex_string );
        printf( "  %s\n", complex_string );
    }

    printf( "\nZeros (z plane)\n" );
    for( int i = 0; i < degree; i++ ) {
        memset( complex_string, 0, 64 );
        complex_to_string( -zeros[i], complex_string );
        printf( "  %s\n", complex_string );
    }

    printf( "\nCoefficients\n" );
    for( int i = 0; i <= degree; i++ ) {
        printf(
            "  a[% 1d]=% 1f    b[% 1d]=% 1f\n",
            -i, a[i],
            -i, b[i]
        );
    }

    printf( "\n" );
} /* ButterworthLowpass::print_filter() */


ButterworthLowpass::~ButterworthLowpass() {
    delete[] a;
    delete[] b;
    delete[] z_poles;
    delete[] zeros;
} /* ButterworthLowpass::~ButterworthLowpass() */


/*----------------------------------------------------------------------------*/


ButterworthHighpass::ButterworthHighpass( double fc, double fs, int degree ) {
    if( fc >= fs/2.0 ) {
        throw( FILTERGEN__CUTOFF_FREQ_TOO_HIGH );
    }
    if( fc < 0.0 || fs < 0.0 ) {
        throw( FILTERGEN__NEGATIVE_FREQ );
    }
    if( degree < 2 ) {
        throw( FILTERGEN__INVALID_DEGREE );
    }

    cutoff_freq = fc;
    sample_freq = fs;

    a = new double[degree+1];
    b = new double[degree+1];
    this->degree = degree;

    x = new double[degree+1];
    y = new double[degree+1];

    z_poles = new std::complex<double>[degree];
    zeros   = new std::complex<double>[degree];


    // Frequency prewarping
    double Fc = fs / M_PI * tan( M_PI * fc / fs );
    double wc = 2.0 * M_PI * Fc;

    // Calculate the poles in the s plane and convert them to the z plane
    for( int k = 0; k < degree; k++ ) {
        double theta = (M_PI + 2.0*M_PI*k) / (2.0 * degree) + M_PI/2.0;
        std::complex<double> s_pole = wc / exp( std::complex<double>(0.0, theta) );

        // The minus in front prepares the pole for the polynomial
        // expansion in which a part of the polynomial is like (z - pole)
        z_poles[k] = -(1.0 + s_pole/(2.0*fs)) / (1.0 - s_pole/(2.0*fs));
    }

    // Calculate the unnormalized numerator coefficients (b coefficients)
    // similar to the Pascal's triangle
    for( int i = 0; i < degree; i++ ) {
        zeros[i] = -1.0;
    }
    std::complex<double> b_coeffs_complex[degree+1];
    expand_polynomial( zeros, b_coeffs_complex, degree );

    // Calculate the numerator coefficients (a coefficients)
    std::complex<double> a_coeffs_complex[degree+1];
    expand_polynomial( z_poles, a_coeffs_complex, degree );

    double a_coeffs[degree+1], b_coeffs[degree+1];
    complex_to_real( a_coeffs_complex, a_coeffs, degree+1 );
    complex_to_real( b_coeffs_complex, b_coeffs, degree+1 );

    // Determine the gain normalization factor
    double a_sum = 0.0, b_sum = 0.0;
    for( int i = 0; i <= degree; i++ ) {
        a_sum += fabs( a_coeffs[i] );
        b_sum += fabs( b_coeffs[i] );
    }

    double gain_normalization = a_sum / b_sum;

    // Normalize the numerator (b) coefficients and turn around their order
    // to map e.g. z^0 to z^-2 and z^1 to z^-1
    for( int i = 0; i <= degree; i++ ) {
        b_coeffs[i] *= gain_normalization;

        a[degree-i] = a_coeffs[i];
        b[degree-i] = b_coeffs[i];
    }
} /* ButterworthHighpass::ButterworthHighpass() */

void ButterworthHighpass::run_filter( double* input, double* output, int buf_size ) {
    for( int i = 0; i < buf_size; i++ ) {
        for( int j = degree; j >= 1 ; j-- ) {
            x[j] = x[j-1];
            y[j] = y[j-1];
        }

        x[0] = input[i];
        y[0] = 0.0;

        for( int j = 0; j <= degree; j++ ) {
            y[0] += b[j] * x[j];
        }
        for( int j = 1; j <= degree; j++ ) {
            y[0] -= a[j] * y[j];
        }

        output[i] = y[0];
    }
} /* ButterworthHighpass::run_filter() */

void ButterworthHighpass::print_filter( void ) {
    printf( "-------------------------------------------\n" );
    printf( "BUTTERWORTH HIGH PASS FILTER " );

    printf( "(Degree=%d)\n", degree );

    printf( "  Cutoff Frequency   : " );
    print_frequency( cutoff_freq, true );
    printf( "  Sampling Frequency : " );
    print_frequency( sample_freq, true );
    printf( "\n" );

    printf( "Poles (z plane)\n" );
    char complex_string[64];
    for( int i = 0; i < degree; i++ ) {
        memset( complex_string, 0, 64 );
        complex_to_string( -z_poles[i], complex_string );
        printf( "  %s\n", complex_string );
    }

    printf( "\nZeros (z plane)\n" );
    for( int i = 0; i < degree; i++ ) {
        memset( complex_string, 0, 64 );
        complex_to_string( -zeros[i], complex_string );
        printf( "  %s\n", complex_string );
    }

    printf( "\nCoefficients\n" );
    for( int i = 0; i <= degree; i++ ) {
        printf(
            "  a[% 1d]=% 1f    b[% 1d]=% 1f\n",
            -i, a[i],
            -i, b[i]
        );
    }

    printf( "\n" );
} /* ButterworthHighpass::print_filter() */


ButterworthHighpass::~ButterworthHighpass() {
    delete[] a;
    delete[] b;
    delete[] z_poles;
    delete[] zeros;
} /* ButterworthHighpass::~ButterworthHighpass() */


/*----------------------------------------------------------------------------*/


ButterworthBandpass::ButterworthBandpass( double fc, double bw, double fs, int degree ) {
    if( fc < 0.0 || fs < 0.0 || bw < 0.0 ) {
        throw( FILTERGEN__NEGATIVE_FREQ );
    }
    if( degree < 2 ) {
        throw( FILTERGEN__INVALID_DEGREE );
    }
    if( fc-bw < 0.0 || fc+bw >= fs/2.0 ) {
        throw( FILTERGEN__CUTOFF_FREQ_TOO_HIGH );
    }

    center_freq = fc;
    bandwidth   = bw;
    sample_freq = fs;

    a = new double[2*degree+1];
    b = new double[2*degree+1];
    this->degree = 2*degree;

    x = new double[2*degree+1];
    y = new double[2*degree+1];

    z_poles = new std::complex<double>[2*degree];
    zeros   = new std::complex<double>[2*degree];


    // Frequency prewarping
    double f1 = fc - bw / 2.0;
    double f2 = fc + bw / 2.0;
    double F1 = fs / M_PI * tan( (M_PI*f1) / fs );
    double F2 = fs / M_PI * tan( (M_PI*f2) / fs );
    double BW = F2 - F1;
    double F0 = sqrt( F1 * F2 );
    double wc = 2.0 * M_PI * F0;

    // Calculate the poles in the s plane and convert them to the z plane
    std::complex<double> s_poles[2*degree];
    for( int k = 0; k < degree; k++ ) {
        double theta = (M_PI + 2.0*M_PI*k) / (2.0 * degree) + M_PI/2.0;
        std::complex<double> s_pole = exp( std::complex<double>(0.0, theta) );

        s_poles[2*k] =
            BW / (2.0*F0) * s_pole -
            std::complex<double>(0.0, 1.0) * sqrt( 1.0 - pow(BW/(2.0*F0) * s_pole, 2.0) );
        s_poles[2*k+1] =
            BW / (2.0*F0) * s_pole +
            std::complex<double>(0.0, 1.0) * sqrt( 1.0 - pow(BW/(2.0*F0) * s_pole, 2.0) );

        s_poles[2*k]   *= wc;
        s_poles[2*k+1] *= wc;

        // The minus in front prepares the pole for the polynomial
        // expansion in which a part of the polynomial is like (z - pole)
        z_poles[2*k] =
            -( 1.0 + s_poles[2*k]/(2.0*fs) ) /
            ( 1.0 - s_poles[2*k]/(2.0*fs) );
        z_poles[2*k+1] =
            -( 1.0 + s_poles[2*k+1]/(2.0*fs) ) /
            ( 1.0 - s_poles[2*k+1]/(2.0*fs) );
    }

    for( int i = 0; i < degree; i++ ) {
        zeros[i] = 1.0;
        zeros[degree+i] = -1.0;
    }

    std::complex<double> b_coeffs_complex[2*degree+1];
    expand_polynomial( zeros, b_coeffs_complex, 2*degree );

    // Calculate the numerator coefficients (a coefficients)
    std::complex<double> a_coeffs_complex[2*degree+1];
    expand_polynomial( z_poles, a_coeffs_complex, 2*degree );

    double a_coeffs[2*degree+1], b_coeffs[2*degree+1];
    complex_to_real( a_coeffs_complex, a_coeffs, 2*degree+1 );
    complex_to_real( b_coeffs_complex, b_coeffs, 2*degree+1 );

    // Calculate the gain normalization factor K
    double w0 = 2.0 * M_PI * ( fc / fs );
    std::complex<double> a_sum = 0.0, b_sum = 0.0;

    for( int i = 0; i <= 2 * degree; i++ ) {
        std::complex<double> zi = exp(-std::complex<double>(0.0, 1.0) * w0 * (double)i);

        a_sum += a_coeffs[i] * zi;
        b_sum += b_coeffs[i] * zi;
    }

    double gain_normalization = abs(a_sum / b_sum);

    // Normalize the numerator (b) coefficients and turn around their order
    // to map e.g. z^0 to z^-2 and z^1 to z^-1
    for( int i = 0; i < 2*degree+1; i++ ) {
        b_coeffs[i] *= gain_normalization;

        a[2*degree-i] = a_coeffs[i];
        b[2*degree-i] = b_coeffs[i];
    }
} /* ButterworthBandpass::ButterworthBandpass() */


static ButterworthBandpass* ButterworthBandpass::from_to(
    double lower_freq, double upper_freq, double fs, int degree ) {

    if( lower_freq < 0.0 || upper_freq < 0.0 ) {
        throw( FILTERGEN__NEGATIVE_FREQ );
    }
    if( upper_freq <= lower_freq ) {
        throw( FILTERGEN__INVALID_FREQ );
    }

    double fc = (upper_freq + lower_freq) / 2.0;
    double bw = (upper_freq - lower_freq) / 2.0;

    return new ButterworthBandpass( fc, bw, fs, degree );
} /* ButterworthBandpass::from_to() */


void ButterworthBandpass::run_filter( double* input, double* output, int buf_size ) {
    for( int i = 0; i < buf_size; i++ ) {
        for( int j = degree; j >= 1 ; j-- ) {
            x[j] = x[j-1];
            y[j] = y[j-1];
        }

        x[0] = input[i];
        y[0] = 0.0;

        for( int j = 0; j <= degree; j++ ) {
            y[0] += b[j] * x[j];
        }
        for( int j = 1; j <= degree; j++ ) {
            y[0] -= a[j] * y[j];
        }

        output[i] = y[0];
    }
} /* ButterworthBandpass::run_filter() */

void ButterworthBandpass::print_filter( void ) {
    printf( "-------------------------------------------\n" );
    printf( "BUTTERWORTH BAND PASS FILTER " );

    printf( "(Degree=%d)\n", degree );

    printf( "  Cutoff Frequency   : " );
    print_frequency( center_freq, true );
    printf( "  Bandwidth          : " );
    print_frequency( bandwidth, true );
    printf( "  Sampling Frequency : " );
    print_frequency( sample_freq, true );
    printf( "\n" );

    printf( "Poles (z plane)\n" );
    char complex_string[64];
    for( int i = 0; i < degree; i++ ) {
        memset( complex_string, 0, 64 );
        complex_to_string( -z_poles[i], complex_string );
        printf( "  %s\n", complex_string );
    }

    printf( "\nZeros (z plane)\n" );
    for( int i = 0; i < degree; i++ ) {
        memset( complex_string, 0, 64 );
        complex_to_string( -zeros[i], complex_string );
        printf( "  %s\n", complex_string );
    }

    printf( "\nCoefficients\n" );
    for( int i = 0; i <= degree; i++ ) {
        printf(
            "  a[% 1d]=% 1f    b[% 1d]=% 1f\n",
            -i, a[i],
            -i, b[i]
        );
    }

    printf( "\n" );
} /* ButterworthBandpass::print_filter() */


ButterworthBandpass::~ButterworthBandpass() {
    delete[] a;
    delete[] b;
    delete[] z_poles;
    delete[] zeros;
} /* ButterworthBandpass::~ButterworthBandpass() */
