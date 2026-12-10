#ifndef FILTERS_H
#define FILTERS_H

#include <complex.h>

typedef struct Filter Filter;


enum Status {
    FILTERGEN__SUCCESS,
    FILTERGEN__CUTOFF_FREQ_TOO_HIGH,
    FILTERGEN__NEGATIVE_FREQ,
    FILTERGEN__INVALID_FREQ,
    FILTERGEN__INVALID_DEGREE
};



/*
Calculate the coefficients of a low pass filter implemented as an
n-th degree Butterworth IIR filter

Args:
 - filter   : Filter handle (will be initialized in this function)
 - fc       : Cutoff frequency in Hz
 - fs       : Sampling frequency in Hz
 - degree   : Degree of the Butterworth filter

Returns:
 - Status   : FILTERGEN__SUCCESS
                (On success, no error)

              FILTERGEN__CUTOFF_FREQ_TOO_HIGH
                (Cutoff frequency too high - must be smaller than half the
                sampling frequency fs) -> Sampling theorem
              FILTERGEN__NEGATIVE_FREQ
                (If fc or fs are negative - must be positive)
              FILTERGEN__INVALID_DEGREE
                (The degree must be at least 2)
*/
int butterworth_lowpass( Filter** filter, double fc, double fs, int degree );


/*
Calculate the coefficients of a high pass filter implemented as an
n-th degree Butterworth IIR filter

Args:
 - filter   : Filter handle (will be initialized in this function)
 - fc       : Cutoff frequency in Hz
 - fs       : Sampling frequency in Hz
 - degree   : Degree of the Butterworth filter

Returns:
 - Status   : FILTERGEN__SUCCESS
                (On success, no error)

              FILTERGEN__CUTOFF_FREQ_TOO_HIGH
                (Cutoff frequency too high - must be smaller than half the
                sampling frequency fs) -> Sampling theorem
              FILTERGEN__NEGATIVE_FREQ
                (If fc or fs are negative - must be positive)
              FILTERGEN__INVALID_DEGREE
                (The degree must be at least 2)
*/
int butterworth_highpass( Filter** filter, double fc, double fs, int degree );


/*
Calculate the coefficients of a band pass filter implemented as an
n-th degree Butterworth IIR filter

Args:
 - filter   : Filter handle (will be initialized in this function)
 - fc       : Center frequency in Hz
 - bw       : Band width in Hz
 - fs       : Sampling frequency in Hz
 - degree   : Degree of the Butterworth filter

Returns:
 - Status   : FILTERGEN__SUCCESS
                (On success, no error)

              FILTERGEN__CUTOFF_FREQ_TOO_HIGH
                (The center frequency must be smaller than fs/2 and the band
                 may also not stretch to frequencies lower than 0 Hz or higher
                 than fs/2) -> Sampling theorem
              FILTERGEN__NEGATIVE_FREQ
                (If fc or fs are negative - must be positive)
              FILTERGEN__INVALID_DEGREE
                (The degree must be at least 2)
*/
int butterworth_bandpass( Filter** filter, double fc, double bw, double fs, int degree );

/*
Calculate the coefficients of a band pass filter implemented as an
n-th degree Butterworth IIR filter (with lower and upper frequency)

Args:
 - filter     : Filter handle (will be initialized in this function)
 - lower_freq : Lower frequency of the passband in Hz
 - upper_freq : Upper frequency of the passband in Hz
 - fs         : Sampling frequency in Hz
 - degree     : Degree of the Butterworth filter

Returns:
 - Status   : FILTERGEN__SUCCESS
                (On success, no error)

              FILTERGEN__CUTOFF_FREQ_TOO_HIGH
                (The center frequency must be smaller than fs/2 and the band
                 may also not stretch to frequencies lower than 0 Hz or higher
                 than fs/2) -> Sampling theorem
              FILTERGEN__INVALID_FREQ
                (If upper_freq is equal or smaller than lower_freq)
              FILTERGEN__NEGATIVE_FREQ
                (If fc or fs are negative - must be positive)
              FILTERGEN__INVALID_DEGREE
                (The degree must be at least 2)
*/
int butterworth_bandpass_from_to(
    Filter** filter, double lower_freq, double upper_freq, double fs, int degree );


/*
Send samples through the IIR filter

Args:
 - filter   : Pointer to the filter handle
 - input    : Array of input samples
 - output   : Array to write the filtered samples into (must be of equal size
              as the input array)
 - buf_size : Number of samples in the input/output buffer
*/
void run_filter( Filter* filter, double* input, double* output, int buf_size );


/*
Print a description of the generated filter with the filter type,
its degree and its coefficients

Args:
 - filter   : Pointer to the filter handle
*/
void print_filter( Filter* filter );


/*
Deallocate the memory for the filter handle

Args:
 - filter   : Pointer to the filter handle
*/
void destroy_filter( Filter* filter );

#endif
