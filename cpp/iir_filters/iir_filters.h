#ifndef IIR_FILTERS_H
#define IIR_FILTERS_H

#include <complex>
#include <cstdio>

enum FilterExceptions {
    FILTERGEN__CUTOFF_FREQ_TOO_HIGH,
    FILTERGEN__NEGATIVE_FREQ,
    FILTERGEN__INVALID_FREQ,
    FILTERGEN__INVALID_DEGREE
};

/*----------------------------------------------------------------------------*/
// ABSTRACT FILTER CLASS

class Filter {
public:
    /*
    Send samples through the IIR filter

    Args:
    - input    : Array of input samples
    - output   : Array to write the filtered samples into (must be of equal size
                as the input array)
    - buf_size : Number of samples in the input/output buffer
    */
    virtual void run_filter( double* input, double* output, int buf_size ) = 0;

    /*
    Print a description of the generated filter with the filter type,
    its degree and its coefficients
    */
    virtual void print_filter( void ) = 0;

    // DESTRUCTOR
    virtual ~Filter() = default;

private:
    double* a;
    double* b;
    int degree;

    double* x;
    double* y;

    std::complex<double>* z_poles;
    std::complex<double>* zeros;
};


/*----------------------------------------------------------------------------*/
// CONCRETE FILTERS


class ButterworthLowpass : public Filter {
public:
    /*
    Create a Butterworth low pass filter

    Args:
    - fc       : Cutoff frequency in Hz
    - fs       : Sampling frequency in Hz
    - degree   : Degree of the Butterworth filter

    Throws:
    - FILTERGEN__CUTOFF_FREQ_TOO_HIGH
        (Cutoff frequency too high - must be smaller than half the
        sampling frequency fs) -> Sampling theorem
    - FILTERGEN__NEGATIVE_FREQ
        (If fc or fs are negative - must be positive)
    - FILTERGEN__INVALID_DEGREE
        (The degree must be at least 2)
    */
    ButterworthLowpass( double fc, double fs, int degree );

    /*
    Send samples through the IIR filter

    Args:
    - input    : Array of input samples
    - output   : Array to write the filtered samples into (must be of equal size
                as the input array)
    - buf_size : Number of samples in the input/output buffer
    */
    void run_filter( double* input, double* output, int buf_size );

    /*
    Print a description of the generated filter with the filter type,
    its degree and its coefficients
    */
    void print_filter( void );

private:
    ~ButterworthLowpass();

    double cutoff_freq;
    double sample_freq;

    double* a;
    double* b;
    int degree;

    double* x;
    double* y;

    std::complex<double>* z_poles;
    std::complex<double>* zeros;
};


class ButterworthHighpass : public Filter {
public:
    /*
    Create a Butterworth high pass filter

    Args:
    - fc       : Cutoff frequency in Hz
    - fs       : Sampling frequency in Hz
    - degree   : Degree of the Butterworth filter

    Throws:
    - FILTERGEN__CUTOFF_FREQ_TOO_HIGH
        (Cutoff frequency too high - must be smaller than half the
        sampling frequency fs) -> Sampling theorem
    - FILTERGEN__NEGATIVE_FREQ
        (If fc or fs are negative - must be positive)
    - FILTERGEN__INVALID_DEGREE
        (The degree must be at least 2)
    */
    ButterworthHighpass( double fc, double fs, int degree );

    /*
    Send samples through the IIR filter

    Args:
    - input    : Array of input samples
    - output   : Array to write the filtered samples into (must be of equal size
                as the input array)
    - buf_size : Number of samples in the input/output buffer
    */
    void run_filter( double* input, double* output, int buf_size );

    /*
    Print a description of the generated filter with the filter type,
    its degree and its coefficients
    */
    void print_filter( void );

private:
    ~ButterworthHighpass();

    double cutoff_freq;
    double sample_freq;

    double* a;
    double* b;
    int degree;

    double* x;
    double* y;

    std::complex<double>* z_poles;
    std::complex<double>* zeros;
};



class ButterworthBandpass : public Filter {
public:
    /*
    Create a Butterworth band pass filter

    Args:
    - fc       : Cutoff frequency in Hz
    - bw       : Band width in Hz
    - fs       : Sampling frequency in Hz
    - degree   : Degree of the Butterworth filter

    Throws:
    - FILTERGEN__CUTOFF_FREQ_TOO_HIGH
        (The center frequency must be smaller than fs/2 and the band
         may also not stretch to frequencies lower than 0 Hz or higher
         than fs/2) -> Sampling theorem
    - FILTERGEN__NEGATIVE_FREQ
        (If fc or fs are negative - must be positive)
    - FILTERGEN__INVALID_DEGREE
        (The degree must be at least 2)
    */
    ButterworthBandpass( double fc, double bw, double fs, int degree );


    /*
    Create a Butterworth band pass filter with a lower and an
    upper frequency

    Args:
     - lower_freq : Lower frequency of the passband in Hz
     - upper_freq : Upper frequency of the passband in Hz
     - fs         : Sampling frequency in Hz
     - degree     : Degree of the Butterworth filter

    Throws:
    - FILTERGEN__CUTOFF_FREQ_TOO_HIGH
        (The center frequency must be smaller than fs/2 and the band
         may also not stretch to frequencies lower than 0 Hz or higher
         than fs/2) -> Sampling theorem
    - FILTERGEN__INVALID_FREQ
        (If upper_freq is equal or smaller than lower_freq)
    - FILTERGEN__NEGATIVE_FREQ
        (If fc or fs are negative - must be positive)
    - FILTERGEN__INVALID_DEGREE
        (The degree must be at least 2)
    */
    static ButterworthBandpass* from_to(
        double lower_freq, double upper_freq, double fs, int degree );


    /*
    Send samples through the IIR filter

    Args:
    - input    : Array of input samples
    - output   : Array to write the filtered samples into (must be of equal size
                as the input array)
    - buf_size : Number of samples in the input/output buffer
    */
    void run_filter( double* input, double* output, int buf_size );

    /*
    Print a description of the generated filter with the filter type,
    its degree and its coefficients
    */
    void print_filter( void );

private:
    ~ButterworthBandpass();

    double center_freq;
    double bandwidth;
    double sample_freq;

    double* a;
    double* b;
    int degree;

    double* x;
    double* y;

    std::complex<double>* z_poles;
    std::complex<double>* zeros;
};

#endif
