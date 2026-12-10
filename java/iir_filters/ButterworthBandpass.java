package iir_filters;

public class ButterworthBandpass extends Filter {
    /*
    Create a Butterworth band pass filter

    Args:
    - fc       : Cutoff frequency in Hz
    - bw       : Band width in Hz
    - fs       : Sampling frequency in Hz
    - degree   : Degree of the Butterworth filter

    Throws ArithmeticException:
    - Cutoff frequency too high
        (The center frequency must be smaller than fs/2 and the band
         may also not stretch to frequencies lower than 0 Hz or higher
         than fs/2) -> Sampling theorem
    - Negative frequency
        (If fc or fs are negative - must be positive)
    - Invalid degree
        (The degree must be at least 2)
    */
    public ButterworthBandpass( double fc, double bw, double fs, int degree ) {
        if( fc < 0.0 || fs < 0.0 || bw < 0.0 ) {
            throw new ArithmeticException( "ERROR: Negative frequency" );
        }
        if( degree < 2 ) {
            throw new ArithmeticException( "ERROR: Invalid degree" );
        }
        if( fc-bw < 0.0 || fc+bw >= fs/2.0 ) {
            throw new ArithmeticException( "ERROR: Cutoff frequency too high" );
        }

        center_freq = fc;
        bandwidth = bw;
        sample_freq = fs;

        a = new double[2*degree+1];
        b = new double[2*degree+1];
        this.degree = 2*degree;

        x = new double[2*degree+1];
        y = new double[2*degree+1];

        z_poles = new Complex[2*degree];
        zeros   = new Complex[2*degree];


        // Frequency prewarping
        double f1 = fc - bw / 2.0;
        double f2 = fc + bw / 2.0;
        double F1 = fs / Math.PI * Math.tan( (Math.PI*f1) / fs );
        double F2 = fs / Math.PI * Math.tan( (Math.PI*f2) / fs );
        double BW = F2 - F1;
        double F0 = Math.sqrt( F1 * F2 );
        double wc = 2.0 * Math.PI * F0;

        // Calculate the poles in the s plane and convert them to the z plane
        Complex[] s_poles = new Complex[2*degree];
        for( int k = 0; k < degree; k++ ) {
            double theta = (Math.PI + 2.0*Math.PI*k) / (2.0 * degree) + Math.PI/2.0;
            Complex s_pole = ( new Complex(0.0, theta) ).exp();

            s_poles[2*k] =
                new Complex(BW / (2.0*F0), 0.0).multiply(s_pole).subtract(
                Complex.I.multiply(( Complex.ONE.subtract((new Complex(BW/(2.0*F0), 0.0).multiply(s_pole)).pow(2) ) ).sqrt() ));
            s_poles[2*k+1] =
                new Complex(BW / (2.0*F0), 0.0).multiply(s_pole).add(
                Complex.I.multiply(( Complex.ONE.subtract((new Complex(BW/(2.0*F0), 0.0).multiply(s_pole)).pow(2) )).sqrt() ));

            s_poles[2*k]   = s_poles[2*k].multiply(wc);
            s_poles[2*k+1] = s_poles[2*k+1].multiply(wc);

            // The minus in front prepares the pole for the polynomial
            // expansion in which a part of the polynomial is like (z - pole)
            z_poles[2*k] =
                (( Complex.ONE.add(s_poles[2*k].divide(2.0*fs) )).divide(
                ( Complex.ONE.subtract(s_poles[2*k].divide(2.0*fs) )))).minus();
            z_poles[2*k+1] =
                ( Complex.ONE.add(s_poles[2*k+1].divide(2.0*fs) )).divide(
                ( Complex.ONE.subtract(s_poles[2*k+1].divide((2.0*fs)) ))).minus();
        }

        for( int i = 0; i < degree; i++ ) {
            zeros[i] = Complex.ONE;
            zeros[degree+i] = new Complex( -1.0, 0.0 );
        }


        Complex[] b_coeffs_complex =
            FilterUtils.expand_polynomial( zeros, 2*degree );

        // Calculate the numerator coefficients (a coefficients)
        Complex[] a_coeffs_complex =
            FilterUtils.expand_polynomial( z_poles, 2*degree );

        double []
            a_coeffs = FilterUtils.complex_to_real( a_coeffs_complex ),
            b_coeffs = FilterUtils.complex_to_real( b_coeffs_complex );


        // Calculate the gain normalization factor K
        double w0 = 2.0 * Math.PI * ( fc / fs );
        Complex a_sum = new Complex(0.0, 0.0), b_sum = new Complex(0.0, 0.0);

        for( int i = 0; i <= 2 * degree; i++ ) {
            Complex zi = (new Complex(0.0, -1.0).multiply(w0 * (double)i)).exp();

            a_sum = a_sum.add( zi.multiply(a_coeffs[i]) );
            b_sum = b_sum.add( zi.multiply(b_coeffs[i]) );
        }

        double gain_normalization = (a_sum.divide(b_sum)).norm();

        // Normalize the numerator (b) coefficients and turn around their order
        // to map e.g. z^0 to z^-2 and z^1 to z^-1
        for( int i = 0; i < 2*degree+1; i++ ) {
            b_coeffs[i] *= gain_normalization;

            a[2*degree-i] = a_coeffs[i];
            b[2*degree-i] = b_coeffs[i];
        }
    } /* ButterworthBandpass() */


    /*
    Create a Butterworth band pass filter with a lower and an
    upper frequency

    Args:
     - lower_freq : Lower frequency of the passband in Hz
     - upper_freq : Upper frequency of the passband in Hz
     - fs         : Sampling frequency in Hz
     - degree     : Degree of the Butterworth filter

    Throws ArithmeticException:
    - Cutoff frequency too high
        (The center frequency must be smaller than fs/2 and the band
         may also not stretch to frequencies lower than 0 Hz or higher
         than fs/2) -> Sampling theorem
    - Negative frequency
        (If fc or fs are negative - must be positive)
    - Invalid frequency
        (If the upper frequency is less than the lower frequency)
    - Invalid degree
        (The degree must be at least 2)
    */
    public static ButterworthBandpass from_to(
        double lower_freq, double upper_freq, double fs, int degree
    )
    {
        if( lower_freq < 0.0 || upper_freq < 0.0 ) {
            throw new ArithmeticException( "ERROR: Negative frequency" );
        }
        if( upper_freq <= lower_freq ) {
            throw new ArithmeticException(
                "ERROR: Upper frequency is less than lower frequency"
            );
        }

        double fc = (upper_freq + lower_freq) / 2.0;
        double bw = (upper_freq - lower_freq) / 2.0;

        return new ButterworthBandpass( fc, bw, fs, degree );
    } /* from_to() */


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
        System.out.printf( "BUTTERWORTH BAND PASS FILTER " );

        System.out.printf( "(Degree=%d)\n", degree );

        System.out.printf( "  Center Frequency   : " );
        FilterUtils.print_frequency( center_freq, true );
        System.out.printf( "  Bandwidth          : " );
        FilterUtils.print_frequency( bandwidth, true );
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


    private double center_freq;
    private double bandwidth;
    private double sample_freq;

    private double[] a;
    private double[] b;
    private int degree;

    private double[] x;
    private double[] y;

    private Complex[] z_poles;
    private Complex[] zeros;
}
