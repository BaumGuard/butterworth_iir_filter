package iir_filters;

public class ButterworthHighpass extends Filter {
    /*
    Create a Butterworth high pass filter

    Args:
    - fc       : Cutoff frequency in Hz
    - fs       : Sampling frequency in Hz
    - degree   : Degree of the Butterworth filter

    Throws:
    - Cutoff frequency too high
        (Cutoff frequency too high - must be smaller than half the
        sampling frequency fs) -> Sampling theorem
    - Negative frequency
        (If fc or fs are negative - must be positive)
    - Invalid degree
        (The degree must be at least 2)
    */
    public ButterworthHighpass( double fc, double fs, int degree ) {
        if( fc >= fs/2.0 ) {
            throw new ArithmeticException( "ERROR: Cutoff frequency too high" );
        }
        if( fc < 0.0 || fs < 0.0 ) {
            throw new ArithmeticException( "ERROR: Negative frequency" );
        }
        if( degree < 2 ) {
            throw new ArithmeticException( "ERROR: Invalid degree" );
        }


        cutoff_freq = fc;
        sample_freq = fs;

        a = new double[degree+1];
        b = new double[degree+1];
        this.degree = degree;

        x = new double[degree+1];
        y = new double[degree+1];

        z_poles = new Complex[degree];
        zeros   = new Complex[degree];


        // Frequency prewarping
        double Fc = fs / Math.PI * Math.tan( Math.PI * fc / fs );
        double wc = 2.0 * Math.PI * Fc;

        // Calculate the poles in the s plane and convert them to the z plane
        for( int k = 0; k < degree; k++ ) {
            double theta = (Math.PI + 2.0*Math.PI*k) / (2.0 * degree) + Math.PI/2.0;
            Complex s_pole = new Complex(wc, 0.0).divide( ( new Complex(0.0, theta) ).exp() );

            // The minus in front prepares the pole for the polynomial
            // expansion in which a part of the polynomial is like (z - pole)
            z_poles[k] = ((Complex.ONE.add(s_pole.divide(2.0*fs))).divide((Complex.ONE.subtract(s_pole.divide(2.0*fs))))).minus();
        }

        // Calculate the unnormalized numerator coefficients (b coefficients)
        // similar to the Pascal's triangle
        for( int i = 0; i < degree; i++ ) {
            zeros[i] = new Complex( -1.0, 0.0 );
        }

        Complex[] b_coeffs_complex =
            FilterUtils.expand_polynomial( zeros, degree );

        // Calculate the numerator coefficients (a coefficients)
        Complex[] a_coeffs_complex =
            FilterUtils.expand_polynomial( z_poles, degree );

        double []
            a_coeffs = FilterUtils.complex_to_real( a_coeffs_complex ),
            b_coeffs = FilterUtils.complex_to_real( b_coeffs_complex );

        // Determine the gain normalization factor
        double a_sum = 0.0, b_sum = 0.0;
        for( int i = 0; i <= degree; i++ ) {
            a_sum += Math.abs( a_coeffs[i] );
            b_sum += Math.abs( b_coeffs[i] );
        }

        double gain_normalization = a_sum / b_sum;

        // Normalize the numerator (b) coefficients and turn around their order
        // to map e.g. z^0 to z^-2 and z^1 to z^-1
        for( int i = 0; i <= degree; i++ ) {
            b_coeffs[i] *= gain_normalization;

            a[degree-i] = a_coeffs[i];
            b[degree-i] = b_coeffs[i];
        }
    } /* ButterworthHighpass() */


    /*
    Send samples through the IIR filter

    Args:
    - input    : Array of input samples
    - output   : Array to write the filtered samples into (must be of equal size
                as the input array)
    */
    public void run_filter( double[] input, double[] output ) {
        for( int i = 0; i < input.length; i++ ) {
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
    } /* run_filter() */


    /*
    Print a description of the generated filter with the filter type,
    its degree and its coefficients
    */
    public void print_filter() {
        System.out.printf( "-------------------------------------------\n" );
        System.out.printf( "BUTTERWORTH HIGH PASS FILTER " );

        System.out.printf( "(Degree=%d)\n", degree );

        System.out.printf( "  Cutoff Frequency   : " );
        FilterUtils.print_frequency( cutoff_freq, true );
        System.out.printf( "  Sampling Frequency : " );
        FilterUtils.print_frequency( sample_freq, true );
        System.out.println();

        System.out.printf( "Poles (z plane)\n" );

        for( int i = 0; i < degree; i++ ) {
            System.out.printf( "  " );
            FilterUtils.print_complex( z_poles[i].minus() );
            System.out.println();
        }

        System.out.printf( "\nZeros (z plane)\n" );
        for( int i = 0; i < degree; i++ ) {
            System.out.printf( "  " );
            FilterUtils.print_complex( zeros[i].minus() );
            System.out.println();
        }

        System.out.printf( "\nCoefficients\n" );
        for( int i = 0; i <= degree; i++ ) {
            System.out.printf(
                "  a[% 1d]=% 1f    b[% 1d]=% 1f\n",
                -i, a[i],
                -i, b[i]
            );
        }

        System.out.printf( "\n" );
    } /* print_filter() */


    private double cutoff_freq;
    private double sample_freq;

    private double[] a;
    private double[] b;
    private int degree;

    private double[] x;
    private double[] y;

    private Complex[] z_poles;
    private Complex[] zeros;
}
