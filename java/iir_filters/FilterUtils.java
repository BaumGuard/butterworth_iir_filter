package iir_filters;

public class FilterUtils {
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
    static Complex[] expand_polynomial( Complex[] poly, int degree ) {
        Complex[] exp_poly = new Complex[degree+1];

        // The coefficients of the partially expanded polynomial
        // (left side of the multiplication)
        Complex[] left_poly = new Complex[degree+1];

        // Next factor to multiply left_poly with
        // (right side of the multiplication)
        // The second entry is always 1 (corresponding to the coefficient of z)
        Complex[] right_poly = new Complex[2];


        left_poly[0]  = poly[0];
        left_poly[1]  = new Complex( 1.0, 0.0 );
        right_poly[1] = new Complex( 1.0, 0.0 );

        // Length of the partially expanded polynomial
        int left_len = 2;

        for( int i = 1; i < degree; i++ ) {
            // Reset the coefficients of the expanded polynomial to 0
            for( int j = 0; j <= degree; j++ ) {
                exp_poly[j] = Complex.ZERO;
            }

            // Get next polynomial coefficient from the right side
            right_poly[0] = poly[i];

            // Multiply the left polynomial with the right polynomial
            for( int j = 0; j < left_len; j++ ) {
                for( int k = 0; k < 2; k++ ) {
                    exp_poly[j+k] = exp_poly[j+k].add( left_poly[j].multiply(right_poly[k]) );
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

        return exp_poly;
    } /* expand_polynomial() */


    /*
    Convert an array of complex numbers to real numbers
    by extracting the real part

    Args:
    - src  : Source array of Complex values
    */
    static double[] complex_to_real( Complex[] src ) {
        double[] dest = new double[src.length];
        for( int i = 0; i < src.length; i++ ) {
            dest[i] = src[i].real();
        }

        return dest;
    } /* complex_to_real() */



    /*
    Print a string representation of a complex number

    Args:
    - z    : A complex number
    */
    static void print_complex( Complex z ) {
        String str = "";

        double re = z.real();
        double im = z.imag();

        if( re == 0.0 && im == 0.0 ) {
            System.out.printf( "0" );
            return;
        }

        if( re == 0.0 && im != 0.0 ) {
            if( im % 1.0 == 0.0 ) {
                System.out.printf( "%di", (int)im );
            }
            else {
                System.out.printf( "%fi", im );
            }
            return;
        }

        if( re != 0.0 ) {
            if( re % 1.0 == 0.0 ) {
                System.out.printf( "%d", (int)re );
            }
            else {
                System.out.printf( "%f", re );
            }
        }

        System.out.printf( " " );

        if( im == 0.0 ) {
            return;
        }

        if( im < 0.0 ) {
            System.out.printf( "-" );
        }
        else {
            System.out.printf( "+" );
        }

        System.out.printf( " " );

        im = Math.abs( im );

        if( im % 1.0 == 0.0 ) {
            System.out.printf( "%d", (int)im );
        }
        else {
            System.out.printf( "%f", im );
        }

        System.out.printf( "i" );
    } /* complex_to_string() */


    /*
    Print a frequency in Hz, kHz or MHz

    Args:
    - freq     : Frequency in Hz
    - newline  : Print a new line character at the end
    */
    public static void print_frequency( double freq, boolean newline ) {
        double new_freq = 0.0;
        if( freq < 1000.0 ) {
            new_freq = freq;
        }
        else if( freq >= 1000.0 && freq < 1000000.0 ) {
            new_freq = freq / 1000.0;
        }
        else if( freq >= 1000000.0 && freq < 1000000000.0 ) {
            new_freq = freq / 1000000.0;
        }

        if( new_freq % 1.0 == 0.0 ) {
            if( freq < 1000.0 ) {
                System.out.printf( "% 4d Hz", (int)freq );
            }
            else if( freq >= 1000.0 && freq < 1000000.0 ) {
                System.out.printf( "% 4d kHz", (int)(freq/1000.0) );
            }
            else if( freq >= 1000000.0 && freq < 1000000000.0 ) {
                System.out.printf( "% 4d MHz", (int)(freq/1000000.0) );
            }
        }
        else {
            if( freq < 1000.0 ) {
                System.out.printf( "%.3f Hz", freq );
            }
            else if( freq >= 1000.0 && freq < 1000000.0 ) {
                System.out.printf( "%.3f kHz", (freq/1000.0) );
            }
            else if( freq >= 1000000.0 && freq < 1000000000.0 ) {
                System.out.printf( "%.3f MHz", (freq/1000000.0) );
            }
        }

        if( newline ) {
            System.out.printf( "\n" );
        }
    } /* print_frequency() */
}
