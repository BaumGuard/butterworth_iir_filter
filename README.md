# iir_filters

A collection of implementations of (Butterworth) IIR filters written in the following programming languages:

- C

- C++

- Rust

- Java

## Sources and acknowledgements

The code for the filters is mainly based on these two articles from [DSPRelated.com](https://www.dsprelated.com):

- [Design IIR Butterworth Filters Using 12 Lines of Code - Neil Robertson](https://www.dsprelated.com/showarticle/1119.php)

- [Design IIR Bandpass Filters - Neil Robertson](https://www.dsprelated.com/showarticle/1128.php)

## Usage

All implementations support the creation of **Butterworth low pass**, **high pass** and **band pass filters**, applying the filter to samples and printing the properties of the filter.

The following instructions assume that the code of the programming language you are using is inside the directory `iir_filters` which itself is in the same directory as the file (e.g. `main.c`, `main.cpp`, `main.rs` or `main.java`) you want to include it in.

```
project_dir/
    iir_filters/
    main.(c|cpp|rs|java)
```

### C

Include the header file in your program

```c
#include "iir_filters/iir_filters.h"
```

Add the linker flag `-lm` when compiling with gcc.

Create and initialize a filter

```c
Filter* filter;

// Low pass filter with
// - Cutoff frequency: 5 kHz
// - Sampling frequency: 48 kHz
// - Degree: 2
int status = butterworth_lowpass( &filter, 5.0, 48.0, 2 );
if( status ) {
    return -1;
}


// High pass filter with
// - Cutoff frequency: 5 kHz
// - Sampling frequency: 48 kHz
// - Degree: 2
int status = butterworth_highpass( &filter, 5.0, 48.0, 2 );
if( status ) {
    return -1;
}

// Band pass filter with
// - Center frequency: 5 kHz
// - Bandwidth: 1 kHz
// - Sampling frequency: 48 kHz
// - Degree: 2
int status = butterworth_bandpass( &filter, 5.0, 1.0, 48.0, 2 );
if( status ) {
    return -1;
}

// Band pass filter with
// - Lower frequency: 2 kHz
// - Upper frequency: 10 kHz
// - Sampling frequency: 48 kHz
// - Degree: 2
int status = butterworth_bandpass_from_to( &filter, 2.0, 10.0, 48.0, 2 );
if( status ) {
    return -1;
}
```

Run samples through the filter

```c
#define BUF_SIZE 1024
double input[BUF_SIZE], output[BUF_SIZE];

run_filter( filter, input, output, BUF_SIZE );
```

Print a description of the filter

```c
print_filter( filter );
```

Destroy the filter if not longer needed

```c
destroy_filter( filter );
```

### C++

Include the header file in your program

```cpp
#include "iir_filters/iir_filters.h"
```

Create and initialize a filter

```cpp
// Low pass filter with
// - Cutoff frequency: 5 kHz
// - Sampling frequency: 48 kHz
// - Degree: 2
Filter* filter = new ButterworthLowpass( 5.0, 48.0, 2 );

// High pass filter with
// - Cutoff frequency: 5 kHz
// - Sampling frequency: 48 kHz
// - Degree: 2
Filter* filter = new ButterworthHighpass( 5.0, 48.0, 2 );

// Low pass filter with
// - Center frequency: 5 kHz
// - Bandwidth: 1 kHz
// - Sampling frequency: 48 kHz
// - Degree: 2
Filter* filter = new ButterworthBandpass( 5.0, 1.0, 48.0, 2 );

// Band pass filter with
// - Lower frequency: 2 kHz
// - Upper frequency: 10 kHz
// - Sampling frequency: 48 kHz
// - Degree: 2
Filter* filter = ButterworthBandpass::from_to( 2.0, 10.0, 48.0, 2 );
```

Run samples through the filter

```cpp
#define BUF_SIZE 1024
double input[BUF_SIZE], output[BUF_SIZE];

filter->run_filter( input, output, BUF_SIZE );
```

Print a description of the filter

```cpp
filter->print_filter();
```

Destroy the filter if not longer needed

```cpp
delete filter;
```

### Java

Import the filters

```java
import iir_filters.Filter;
import iir_filters.ButterworthLowpass;
import iir_filters.ButterworthHighpass;
import iir_filters.ButterworthBandpass;
```

```java
// Low pass filter with
// - Cutoff frequency: 5 kHz
// - Sampling frequency: 48 kHz
// - Degree: 2
Filter filter = new ButterworthLowpass( 5.0, 48.0, 2 );

// High pass filter with
// - Cutoff frequency: 5 kHz
// - Sampling frequency: 48 kHz
// - Degree: 2
Filter filter = new ButterworthHighpass( 5.0, 48.0, 2 );

// Band pass filter with
// - Center frequency: 5 kHz
// - Bandwidth: 1 kHz
// - Sampling frequency: 48 kHz
// - Degree: 2
Filter filter = new ButterworthBandpass( 5.0, 1.0, 48.0, 2 );

// Band pass filter with
// - Lower frequency: 2 kHz
// - Upper frequency: 10 kHz
// - Sampling frequency: 48 kHz
// - Degree: 2
Filter filter = ButterworthBandpass.from_to( 2.0, 10.0, 48.0, 2 );
```

Run samples through the filter

```java
final int BUF_SIZE = 1024;
double[] input  = new double[BUF_SIZE];
double[] output = new double[BUF_SIZE];

filter.run_filter( input, output );
```

Print a description of the filter

```java
filter.print_filter();
```

### Rust

Import the filters

```rust
mod iir_filters;
use crate::iir_filters::iir_filters::Filter;
```

Add the module `ǹum` to your project

```bash
cargo add num
```

Create and initialize a filter

```rust
// Low pass filter with
// - Cutoff frequency: 5 kHz
// - Sampling frequency: 48 kHz
// - Degree: 2
let mut filter: Filter = 
    match Filter::butterworth_lowpass( 5.0, 48.0, 2 ) {
        Ok(value) => value,
        Err(e)    => panic!( "Error" )
    };

// High pass filter with
// - Cutoff frequency: 5 kHz
// - Sampling frequency: 48 kHz
// - Degree: 2
let mut filter: Filter = 
    match Filter::butterworth_highpass( 5.0, 48.0, 2 ) {
        Ok(value) => value,
        Err(e)    => panic!( "Error" )
    };

// Band pass filter with
// - Center frequency: 5 kHz
// - Bandwidth: 1 kHz
// - Sampling frequency: 48 kHz
// - Degree: 2
let mut filter: Filter = 
    match Filter::butterworth_bandpass( 5.0, 1.0, 48.0, 2 ) {
        Ok(value) => value,
        Err(e)    => panic!( "Error" )
    };

// Band pass filter with
// - Lower frequency: 2 kHz
// - Upper frequency: 10 kHz
// - Sampling frequency: 48 kHz
// - Degree: 2
let mut filter: Filter = 
    match Filter::butterworth_bandpass_from_to( 2.0, 10.0, 48.0, 2 ) {
        Ok(value) => value,
        Err(e)    => panic!( "Error" )
    };
```

Run samples through the filter

```rust
const BUF_SIZE: usize = 1024;
let input: Vec<f64> = vec![0.0; BUF_SIZE];
let mut output: Vec<f64> = vec![0.0; BUF_SIZE];

filter.run_filter( &input, &mut output );
```

Print a description of the filter

```rust
filter.print_filter();
```
