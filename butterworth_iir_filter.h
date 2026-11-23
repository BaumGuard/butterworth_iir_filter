#ifndef FILTERS_H
#define FILTERS_H

#include <complex.h>

typedef struct filter_t filter_t;


enum Status {
    FILTERGEN__SUCCESS,
    FILTERGEN__CUTOFF_FREQ_TOO_HIGH,
    FILTERGEN__NEGATIVE_FREQ,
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
int butterworth_lpf_iir( filter_t** filter, double fc, double fs, int degree );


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
int butterworth_hpf_iir( filter_t** filter, double fc, double fs, int degree );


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
int butterworth_bpf_iir( filter_t** filter, double fc, double bw, double fs, int degree );

/*
Send samples through the IIR filter

Args:
 - filter   : Pointer to the filter handle
 - input    : Array of input samples
 - output   : Array to write the filtered samples into (must be of equal size
              as the input array)
 - buf_size : Number of samples in the input/output buffer
*/
void run_filter( filter_t* filter, double* input, double* output, int buf_size );


/*
Print a description of the generated filter with the filter type,
its degree and its coefficients

Args:
 - filter   : Pointer to the filter handle
*/
void print_filter( filter_t* filter );


/*
Deallocate the memory for the filter handle

Args:
 - filter   : Pointer to the filter handle
*/
void destroy_filter( filter_t* filter );

#endif
