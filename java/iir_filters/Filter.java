package iir_filters;

public abstract class Filter {
    /*
    Send samples through the IIR filter

    Args:
    - input    : Array of input samples
    - output   : Array to write the filtered samples into (must be of equal size
                as the input array)
    */
    public abstract void run_filter( double[] input, double[] output );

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
