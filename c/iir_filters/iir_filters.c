#include "iir_filters.h"

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>


struct Filter {
    double cutoff_freq;
    double center_freq;
    double bandwidth;
    double sample_freq;

    double* a;
    double* b;
    int degree;
    int type;

    double* x;
    double* y;

    complex double* z_poles;
    complex double* zeros;
};

enum FilterTypes {
    BUTTERWORTH_LOWPASS,
    BUTTERWORTH_HIGHPASS,
    BUTTERWORTH_BANDPASS
};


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
void expand_polynomial( complex double* poly, complex double* exp_poly, int degree ) {
    // The coefficients of the partially expanded polynomial
    // (left side of the multiplication)
    complex double* left_poly =
        (complex double*) calloc( degree+1, sizeof(complex double) );

    // Next factor to multiply left_poly with
    // (right side of the multiplication)
    // The second entry is always 1 (corresponding to the coefficient of z)
    complex double right_poly[2];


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

    free( left_poly );
} /* expand_polynomial() */


/*
Convert an array of complex numbers to real numbers
by extracting the real part

Args:
 - src  : Source array of complex double values
 - dest : Destination array of real double values
 - n    : Length of the array
*/
void complex_to_real( complex double* src, double* dest, int n ) {
    for( int i = 0; i < n; i++ ) {
        dest[i] = creal( src[i] );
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
void complex_to_string( complex double z, char* str ) {
    double re = creal( z );
    double im = cimag( z );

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


/*----------------------------------------------------------------------------*/


int butterworth_lowpass( Filter** filter, double fc, double fs, int degree ) {
    if( fc >= fs/2.0 ) {
        return FILTERGEN__CUTOFF_FREQ_TOO_HIGH;
    }
    if( fc < 0.0 || fs < 0.0 ) {
        return FILTERGEN__NEGATIVE_FREQ;
    }
    if( degree < 2 ) {
        return FILTERGEN__INVALID_DEGREE;
    }

    (*filter) = (Filter*) malloc( sizeof(Filter) );

    (*filter)->cutoff_freq = fc;
    (*filter)->sample_freq = fs;

    (*filter)->a = (double*) calloc( degree+1, sizeof(double) );
    (*filter)->b = (double*) calloc( degree+1, sizeof(double) );
    (*filter)->degree = degree;
    (*filter)->type = BUTTERWORTH_LOWPASS;

    (*filter)->x = (double*) calloc( degree+1, sizeof(double) );
    (*filter)->y = (double*) calloc( degree+1, sizeof(double) );

    (*filter)->z_poles = (complex double*) calloc( degree, sizeof(complex double) );
    (*filter)->zeros   = (complex double*) calloc( degree, sizeof(complex double) );


    // Frequency prewarping
    double Fc = fs / M_PI * tan( M_PI * fc / fs );
    double wc = 2.0 * M_PI * Fc;

    // Calculate the poles in the s plane and convert them to the z plane
    for( int k = 0; k < degree; k++ ) {
        double theta = (M_PI + 2.0*M_PI*k) / (2.0 * degree) + M_PI/2.0;
        complex double s_pole = wc * cexp( theta*I );

        // The minus in front prepares the pole for the polynomial
        // expansion in which a part of the polynomial is like (z - pole)
        (*filter)->z_poles[k] = -(1.0 + s_pole/(2.0*fs)) / (1.0 - s_pole/(2.0*fs));
    }

    // Calculate the unnormalized numerator coefficients (b coefficients)
    // similar to the Pascal's triangle
    for( int i = 0; i < degree; i++ ) {
        (*filter)->zeros[i] = 1.0;
    }
    complex double b_coeffs_complex[degree+1];
    expand_polynomial( (*filter)->zeros, b_coeffs_complex, degree );

    // Calculate the numerator coefficients (a coefficients)
    complex double a_coeffs_complex[degree+1];
    expand_polynomial( (*filter)->z_poles, a_coeffs_complex, degree );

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

        (*filter)->a[degree-i] = a_coeffs[i];
        (*filter)->b[degree-i] = b_coeffs[i];
    }

    return FILTERGEN__SUCCESS;
} /* butterworth_lowpass() */



int butterworth_highpass( Filter** filter, double fc, double fs, int degree ) {
    if( fc >= fs/2.0 ) {
        return FILTERGEN__CUTOFF_FREQ_TOO_HIGH;
    }
    if( fc < 0.0 || fs < 0.0 ) {
        return FILTERGEN__NEGATIVE_FREQ;
    }
    if( degree < 2 ) {
        return FILTERGEN__INVALID_DEGREE;
    }


    (*filter) = (Filter*) malloc( sizeof(Filter) );

    (*filter)->cutoff_freq = fc;
    (*filter)->sample_freq = fs;

    (*filter)->a = (double*) calloc( degree+1, sizeof(double) );
    (*filter)->b = (double*) calloc( degree+1, sizeof(double) );
    (*filter)->degree = degree;
    (*filter)->type = BUTTERWORTH_HIGHPASS;

    (*filter)->x = (double*) calloc( degree+1, sizeof(double) );
    (*filter)->y = (double*) calloc( degree+1, sizeof(double) );

    (*filter)->z_poles = (complex double*) calloc( degree, sizeof(complex double) );
    (*filter)->zeros   = (complex double*) calloc( degree, sizeof(complex double) );


    // Frequency prewarping
    double Fc = fs / M_PI * tan( M_PI * fc / fs );
    double wc = 2.0 * M_PI * Fc;

    // Calculate the poles in the s plane and convert them to the z plane
    for( int k = 0; k < degree; k++ ) {
        double theta = (M_PI + 2.0*M_PI*k) / (2.0 * degree) + M_PI/2.0;
        complex double s_pole = wc / cexp( theta*I );

        // The minus in front prepares the pole for the polynomial
        // expansion in which a part of the polynomial is like (z - pole)
        (*filter)->z_poles[k] = -(1.0 + s_pole/(2.0*fs)) / (1.0 - s_pole/(2.0*fs));
    }

    // Calculate the unnormalized numerator coefficients (b coefficients)
    // similar to the Pascal's triangle
    for( int i = 0; i < degree; i++ ) {
        (*filter)->zeros[i] = -1.0;
    }
    complex double b_coeffs_complex[degree+1];
    expand_polynomial( (*filter)->zeros, b_coeffs_complex, degree );

    // Calculate the numerator coefficients (a coefficients)
    complex double a_coeffs_complex[degree+1];
    expand_polynomial( (*filter)->z_poles, a_coeffs_complex, degree );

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

        (*filter)->a[degree-i] = a_coeffs[i];
        (*filter)->b[degree-i] = b_coeffs[i];
    }

    return FILTERGEN__SUCCESS;
} /* butterworth_highpass() */



int butterworth_bandpass( Filter** filter, double fc, double bw, double fs, int degree ) {
    if( fc < 0.0 || fs < 0.0 || bw < 0.0 ) {
        return FILTERGEN__NEGATIVE_FREQ;
    }
    if( degree < 2 ) {
        return FILTERGEN__INVALID_DEGREE;
    }
    if( fc-bw < 0.0 || fc+bw >= fs/2.0 ) {
        return FILTERGEN__CUTOFF_FREQ_TOO_HIGH;
    }


    (*filter) = (Filter*) malloc( sizeof(Filter) );

    (*filter)->center_freq = fc;
    (*filter)->bandwidth = bw;
    (*filter)->sample_freq = fs;

    (*filter)->a = (double*) calloc( 2*degree+1, sizeof(double) );
    (*filter)->b = (double*) calloc( 2*degree+1, sizeof(double) );
    (*filter)->degree = 2*degree;
    (*filter)->type = BUTTERWORTH_BANDPASS;

    (*filter)->x = (double*) calloc( 2*degree+1, sizeof(double) );
    (*filter)->y = (double*) calloc( 2*degree+1, sizeof(double) );

    (*filter)->z_poles = (complex double*) calloc( 2*degree, sizeof(complex double) );
    (*filter)->zeros   = (complex double*) calloc( 2*degree, sizeof(complex double) );


    // Frequency prewarping
    double f1 = fc - bw / 2.0;
    double f2 = fc + bw / 2.0;
    double F1 = fs / M_PI * tan( (M_PI*f1) / fs );
    double F2 = fs / M_PI * tan( (M_PI*f2) / fs );
    double BW = F2 - F1;
    double F0 = sqrt( F1 * F2 );
    double wc = 2.0 * M_PI * F0;

    // Calculate the poles in the s plane and convert them to the z plane
    complex double s_poles[2*degree];
    for( int k = 0; k < degree; k++ ) {
        double theta = (M_PI + 2.0*M_PI*k) / (2.0 * degree) + M_PI/2.0;
        complex double s_pole = cexp( theta*I );


        s_poles[2*k] =
            BW / (2.0*F0) * s_pole -
            I * csqrt( 1.0 - cpow(BW/(2.0*F0) * s_pole, 2.0) );
        s_poles[2*k+1] =
            BW / (2.0*F0) * s_pole +
            I * csqrt( 1.0 - cpow(BW/(2.0*F0) * s_pole, 2.0) );

        s_poles[2*k]   *= wc;
        s_poles[2*k+1] *= wc;

        // The minus in front prepares the pole for the polynomial
        // expansion in which a part of the polynomial is like (z - pole)
        (*filter)->z_poles[2*k] =
            -( 1.0 + s_poles[2*k]/(2.0*fs) ) /
             ( 1.0 - s_poles[2*k]/(2.0*fs) );
        (*filter)->z_poles[2*k+1] =
            -( 1.0 + s_poles[2*k+1]/(2.0*fs) ) /
             ( 1.0 - s_poles[2*k+1]/(2.0*fs) );
    }


    for( int i = 0; i < degree; i++ ) {
        (*filter)->zeros[i] = 1.0;
        (*filter)->zeros[degree+i] = -1.0;
    }

    complex double b_coeffs_complex[2*degree+1];
    expand_polynomial( (*filter)->zeros, b_coeffs_complex, 2*degree );

    // Calculate the numerator coefficients (a coefficients)
    complex double a_coeffs_complex[2*degree+1];
    expand_polynomial( (*filter)->z_poles, a_coeffs_complex, 2*degree );

    double a_coeffs[2*degree+1], b_coeffs[2*degree+1];
    complex_to_real( a_coeffs_complex, a_coeffs, 2*degree+1 );
    complex_to_real( b_coeffs_complex, b_coeffs, 2*degree+1 );

    // Calculate the gain normalization factor K
    double w0 = 2.0 * M_PI * ( fc / fs );
    complex double a_sum = 0.0, b_sum = 0.0;

    for( int i = 0; i <= 2 * degree; i++ ) {
        complex double zi = cexp(-I * w0 * (double)i);

        a_sum += a_coeffs[i] * zi;
        b_sum += b_coeffs[i] * zi;
    }

    double gain_normalization = cabs(a_sum / b_sum);

    // Normalize the numerator (b) coefficients and turn around their order
    // to map e.g. z^0 to z^-2 and z^1 to z^-1
    for( int i = 0; i < 2*degree+1; i++ ) {
        b_coeffs[i] *= gain_normalization;

        (*filter)->a[2*degree-i] = a_coeffs[i];
        (*filter)->b[2*degree-i] = b_coeffs[i];
    }

    return FILTERGEN__SUCCESS;
} /* butterworth_bandpass() */


int butterworth_bandpass_from_to(
    Filter** filter, double lower_freq, double upper_freq, double fs, int degree
)
{
    if( lower_freq < 0.0 || upper_freq < 0.0 ) {
        return FILTERGEN__NEGATIVE_FREQ;
    }
    if( upper_freq <= lower_freq ) {
        return FILTERGEN__INVALID_FREQ;
    }

    double fc = (upper_freq + lower_freq) / 2.0;
    double bw = (upper_freq - lower_freq) / 2.0;

    return butterworth_bandpass( filter, fc, bw, fs, degree );
} /* butterworth_bandpass_from_to() */


/*----------------------------------------------------------------------------*/


void run_filter( Filter* filter, double* input, double* output, int buf_size ) {
    for( int i = 0; i < buf_size; i++ ) {
        for( int j = filter->degree; j >= 1 ; j-- ) {
            filter->x[j] = filter->x[j-1];
            filter->y[j] = filter->y[j-1];
        }

        filter->x[0] = input[i];
        filter->y[0] = 0.0;

        for( int j = 0; j <= filter->degree; j++ ) {
            filter->y[0] += filter->b[j] * filter->x[j];
        }
        for( int j = 1; j <= filter->degree; j++ ) {
            filter->y[0] -= filter->a[j] * filter->y[j];
        }

        output[i] = filter->y[0];
    }
} /* run_filter() */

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


void print_filter( Filter* filter ) {
    if( filter == NULL ) {
        return;
    }

    printf( "-------------------------------------------\n" );

    switch( filter->type ) {
        case BUTTERWORTH_LOWPASS:
            printf( "BUTTERWORTH LOW PASS FILTER " );
            break;

        case BUTTERWORTH_HIGHPASS:
            printf( "BUTTERWORTH HIGH PASS FILTER " );
            break;

        case BUTTERWORTH_BANDPASS:
            printf( "BUTTERWORTH BAND PASS FILTER " );
            break;
    }

    printf( "(Degree=%d)\n", filter->degree );

    switch( filter->type ) {
        case BUTTERWORTH_LOWPASS:
        case BUTTERWORTH_HIGHPASS:
            printf( "  Cutoff Frequency   : " );
            print_frequency( filter->cutoff_freq, true );
            printf( "  Sampling Frequency : " );
            print_frequency( filter->sample_freq, true );
            break;

        case BUTTERWORTH_BANDPASS:
            printf( "  Center Frequency   : " );
            print_frequency( filter->center_freq, true );
            printf( "  Bandwidth          : " );
            print_frequency( filter->bandwidth, true );
            printf( "  Sampling Frequency : " );
            print_frequency( filter->sample_freq, true );
            break;
    }

    printf( "\nPoles (z plane)\n" );
    char complex_string[64];
    for( int i = 0; i < filter->degree; i++ ) {
        memset( complex_string, 0, 64 );
        complex_to_string( -filter->z_poles[i], complex_string );
        printf( "  %s\n", complex_string );
    }

    printf( "\nZeros (z plane)\n" );
    for( int i = 0; i < filter->degree; i++ ) {
        memset( complex_string, 0, 64 );
        complex_to_string( -filter->zeros[i], complex_string );
        printf( "  %s\n", complex_string );
    }

    printf( "\nCoefficients\n" );
    for( int i = 0; i <= filter->degree; i++ ) {
        printf(
            "  a[% 1d]=% 1f    b[% 1d]=% 1f\n",
            -i, filter->a[i],
            -i, filter->b[i]
        );
    }

    printf( "\n" );
} /* print_filter() */


void destroy_filter( Filter* filter ) {
    if( filter != NULL ) {
        free( filter->a );
        free( filter->b );
        free( filter->z_poles );
        free( filter->zeros );
        free( filter );
    }
} /* destroy_filter() */
