package iir_filters;

public abstract class Filter {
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
    }

    /*
    Print a description of the generated filter with the filter type,
    its degree and its coefficients
    */
    public abstract void print_filter();


    public enum FilterExceptions {
        FILTERGEN__CUTOFF_FREQ_TOO_HIGH,
        FILTERGEN__NEGATIVE_FREQ,
        FILTERGEN__INVALID_DEGREE
    };


    private double[] a;
    private double[] b;
    private int degree;

    private double[] x;
    private double[] y;

    private Complex[] z_poles;
    private Complex[] zeros;
}
