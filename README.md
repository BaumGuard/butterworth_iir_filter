# butterworth_iir_filter

A small library for Butterworth IIR filters which I created for my project [sdr_radio](https://github.com/BaumGuard/sdr_radio).

The library allows the user to easily create **low pass**, **high pass** and **band pass filters** out of parameters such as the *cutoff frequency*, the *sample rate* and the *filter degree* and run the filter on a block of samples. The filter is implemented as a Butterworth IIR filter.

## Sources and Acknowledgements
The code for the filters is mainly based on these two articles from [DSPRelated.com](https://www.dsprelated.com):
- [Design IIR Butterworth Filters Using 12 Lines of Code](https://www.dsprelated.com/showarticle/1119.php)
- [Design IIR Bandpass Filters](https://www.dsprelated.com/showarticle/1128.php)

## Usage
Include the header file `butterworth_iir_filter.h` in your project.
```c
#include "butterworth_iir_filter.h"
```

In order to create and use a filter it is necessary to first create a pointer to a handle object of the datatype `filter_t`.
```c
filter_t* filter;
```

This handle can then be passed to one of the filter generating functions in order to create a low pass, high pass or band pass filter. The following functions are available:
```c
int butterworth_lpf_iir( filter_t** filter, double fc, double fs, int degree );
int butterworth_hpf_iir( filter_t** filter, double fc, double fs, int degree );
int butterworth_bpf_iir( filter_t** filter, double fc, double bw, double fs, int degree );
```

**Example**

Let us consider a low pass filter with the following specifications:
- *Cutoff frequency*: 5 kHz
- *Sampling frequency*: 48 kHz
- *Degree*: 2

Creating this filter would look like this
```c
int status = butterworth_lpf_iir( &filter, 5.0, 48.0, 2 );
if( !status ) {
    // Some action on failure
}
```

All three filter generating functions return a status code as an integer to indicate whether the filter creation was successful or failed due to invalid user inputs. The creation succeeded if the return value is `0`.


You can now use the function `run_filter()` to apply the filter to a block of samples given as an array of `double` values.

**The input and output filter must have equal lengths!**
```c
run_filter( filter, input, output, 4096 );
```
The function reads the samples from the input array, convolves it with the filter coefficients and writes the filter response into the output array. The output array can be the same as the input array if you want to perform the filtering in place.

To take a look at the properties of the generated filter you can use the function `print_filter()`
```c
print_filter( filter );
```
In this case, the output should look like this:
```text
-------------------------------------------
BUTTERWORTH LOW PASS FILTER (Degree=2)

Poles (z plane)
  0.554614 + 0.300924i
  0.554614 - 0.300924i

Zeros (z plane)
  -1 
  -1 

Coefficients
  a[ 0]= 1.000000    b[ 0]= 0.072231
  a[-1]=-1.109229    b[-1]= 0.144462
  a[-2]= 0.398152    b[-2]= 0.072231


``` 

To close the filter and thereby free the memory it allocated, run the function `destroy_filter()`
```c
destroy_filter( filter );
```


## Functions

### Filter creation

#### Low Pass Filter
*Create a low pass filter*

Function name: `butterworth_lpf_iir()`

**Parameters**
| Parameter | Description                                          |
| --------- | ---------------------------------------------------- |
| `filter`  | Filter handle (will be initialized in this function) |
| `fc`      | Cutoff frequency in Hz                               |
| `fs`      | Sampling frequency in Hz                             |
| `degree`  | Degree of the Butterworth filter                     |

**Return value**: Status code
| Status code                       | Numeric representation | Meaning |
| --------------------------------- | ---------------------- | ------- |
| `FILTERGEN__SUCCESS` | `0` | Filter creation successful |
| `FILTERGEN__CUTOFF_FREQ_TOO_HIGH` | `1` | Cutoff frequency too high - must be smaller than half the sampling frequency `fs` &rarr; Sampling theorem |
| `FILTERGEN__NEGATIVE_FREQ` | `2` | If `fc` or `fs` are negative - must be positive |
| `FILTERGEN__INVALID_DEGREE` | `3` | The degree must be at least 2 |

#### High pass filter
*Create a high pass filter*

Function name: `butterworth_hpf_iir()`

**Parameters**
| Parameter | Description                                         |
| -------- | ---------------------------------------------------- |
| `filter` | Filter handle (will be initialized in this function) |
| `fc`     | Cutoff frequency in Hz                               |
| `fs`     | Sampling frequency in Hz                             |
| `degree` | Degree of the Butterworth filter                     |

**Return value**: Status code
| Status code                       | Numeric representation | Meaning |
| --------------------------------- | ---------------------- | ------- |
| `FILTERGEN__SUCCESS` | `0` | Filter creation successful |
| `FILTERGEN__CUTOFF_FREQ_TOO_HIGH` | `1` | Cutoff frequency too high - must be smaller than half the sampling frequency `fs` &rarr; Sampling theorem |
| `FILTERGEN__NEGATIVE_FREQ` | `2` | If `fc` or `fs` are negative - must be positive |
| `FILTERGEN__INVALID_DEGREE` | `3` | The degree must be at least 2 |

#### Band pass filter
*Create a band pass filter*

Function name: `butterworth_bpf_iir()`

**Parameters**
| Parameter | Description                                          |
| --------  | ---------------------------------------------------- |
| `filter`  | Filter handle (will be initialized in this function) |
| `fc`      | Cutoff frequency in Hz                               |
| `bw`      | Band width in Hz                                     |
| `fs`      | Sampling frequency in Hz                             |
| `degree`  | Degree of the Butterworth filter                     |

**Return value**: Status code
| Status code                       | Numeric representation | Meaning |
| --------------------------------- | ---------------------- | ------- |
| `FILTERGEN__SUCCESS` | `0` | Filter creation successful |
| `FILTERGEN__CUTOFF_FREQ_TOO_HIGH` | `1` | The center frequency must be smaller than $\frac{f_s}{2}$ and the band may also not stretch to frequencies lower than 0 Hz or higher than $\frac{f_s}{2}$ &rarr; Sampling theorem |
| `FILTERGEN__NEGATIVE_FREQ` | `2` | If `fc` or `fs` are negative - must be positive |
| `FILTERGEN__INVALID_DEGREE` | `3` | The degree must be at least 2 |


### Filtering
*Send a block of samples through the filter*

Function name: `run_filter()`

**Parameters**
| Parameter  | Description                                                                         |
| ---------- | ----------------------------------------------------------------------------------- |
| `filter`   | Pointer to the filter handle                                                        |
| `input`    | Array of input samples                                                              |
| `output`   | Array to write the filtered samples into (must be of equal size as the input array) |
| `buf_size` | Number of samples in the input/output buffer                                        |


### Filter description
*Show a description of the filter with its type, degree, coefficients, poles and zeros in the console*

Function name: `print_filter()`

**Parameters**
| Parameter | Description                  |
| --------- | ---------------------------- |
| `filter`  | Pointer to the filter handle |


### Closing
*Close the filter and deallocate its memory*

Function name: `destroy_filter()`
| Parameter | Description                  |
| --------- | ---------------------------- |
| `filter`  | Pointer to the filter handle |
