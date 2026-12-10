use num::complex::Complex;
use std::f64::consts::{PI};

pub struct Filter {
    cutoff_freq: f64,
    center_freq: f64,
    bandwidth  : f64,
    sample_freq: f64,

    a: Vec<f64>,
    b: Vec<f64>,
    degree: usize,
    filter_type: FilterTypes,

    x: Vec<f64>,
    y: Vec<f64>,

    z_poles: Vec<Complex<f64>>,
    zeros: Vec<Complex<f64>>
}


pub enum FilterTypes {
    ButterworthLowpass,
    ButterworthHighpass,
    ButterworthBandpass
}

#[derive(Debug)]
pub enum FilterException {
    CutoffFreqTooHigh,
    NegativeFreq,
    InvalidFreq,
    InvalidDegree
}


impl Filter {
    /*
    Create a Butterworth IIR low pass filter

    Args:
    - fc       : Cutoff frequency in Hz
    - fs       : Sampling frequency in Hz
    - degree   : Degree of the Butterworth filter

    Returns:
    - Result<Filter, FilterException>
        -> On Success: Ok(Filter)
        -> On Failure:
            - Err( FilterException::CutoffFreqTooHigh )
            (Cutoff frequency too high - must be smaller than half the
                sampling frequency fs) -> Sampling theorem
            - Err( FilterException::NegativeFreq )
                (If fc or fs are negative - must be positive)
            - Err( FilterException::InvalidDegree )
                (The degree must be at least 2)
    */
    pub fn butterworth_lowpass( fc: f64, fs: f64, degree: usize )
        -> Result<Filter, FilterException>
    {
        if fc >= fs/2.0 {
            return Err( FilterException::CutoffFreqTooHigh );
        }
        if fc < 0.0 || fs < 0.0 {
            return Err( FilterException::NegativeFreq );
        }
        if degree < 2 {
            return Err( FilterException::InvalidDegree );
        }

        let mut filter: Filter = Filter{
            cutoff_freq: fc,
            center_freq: -1.0,
            bandwidth : -1.0,
            sample_freq: fs,

            a: vec![0.0; degree+1],
            b: vec![0.0; degree+1],
            degree: degree,
            filter_type: FilterTypes::ButterworthLowpass,

            x: vec![0.0; degree+1],
            y: vec![0.0; degree+1],

            z_poles: vec![Complex::ZERO; degree],
            zeros: vec![Complex::ZERO; degree]
        };

        // Frequency prewarping
        #[allow(nonstandard_style)]
        let Fc: f64 = fs / PI * f64::tan( PI * fc / fs );
        let wc: f64 = 2.0 * PI * Fc;

        // Calculate the poles in the s plane and convert them to the z plane
        for k in 0..degree as usize {
            let theta: f64 =
                (PI + 2.0*PI*(k as f64)) /
                (2.0 * (degree as f64)) +
                PI/2.0;

            let s_pole: Complex<f64> = wc * (theta * Complex::I).exp();

            // The minus in front prepares the pole for the polynomial
            // expansion in which a part of the polynomial is like (z - pole)
            filter.z_poles[k] =
                -(1.0 + s_pole/(2.0*fs)) /
                (1.0 - s_pole/(2.0*fs));
        }

        // Calculate the unnormalized numerator coefficients (b coefficients)
        // similar to the Pascal's triangle
        for i in 0..degree as usize {
            filter.zeros[i] = Complex::ONE;
        }

        // Calculate the numerator coefficients (a coefficients)
        let b_coeffs_complex = expand_polynomial( &filter.zeros, degree );
        let a_coeffs_complex = expand_polynomial( &filter.z_poles, degree );

        let a_coeffs = complex_to_real( &a_coeffs_complex );
        let mut b_coeffs = complex_to_real( &b_coeffs_complex );

        // Determine the gain normalization factor
        let mut a_sum: f64 = 0.0;
        let mut b_sum: f64 = 0.0;
        for i in 0..=degree as usize {
            a_sum += a_coeffs[i];
            b_sum += b_coeffs[i];
        }

        let gain_normalization: f64 = a_sum / b_sum;

        // Normalize the numerator (b) coefficients and turn around their order
        // to map e.g. z^0 to z^-2 and z^1 to z^-1
        for i in 0..=degree as usize {
            b_coeffs[i] *= gain_normalization;

            filter.a[degree - i] = a_coeffs[i];
            filter.b[degree - i] = b_coeffs[i];
        }

        return Ok( filter );
    } /* butterworth_lowpass() */


    /*
    Create a Butterworth IIR high pass filter

    Args:
    - fc       : Cutoff frequency in Hz
    - fs       : Sampling frequency in Hz
    - degree   : Degree of the Butterworth filter

    Returns:
    - Result<Filter, FilterException>
        -> On Success: Ok(Filter)
        -> On Failure:
            - Err( FilterException::CutoffFreqTooHigh )
            (Cutoff frequency too high - must be smaller than half the
                sampling frequency fs) -> Sampling theorem
            - Err( FilterException::NegativeFreq )
                (If fc or fs are negative - must be positive)
            - Err( FilterException::InvalidDegree )
                (The degree must be at least 2)
    */
    pub fn butterworth_highpass( fc: f64, fs: f64, degree: usize )
        -> Result<Filter, FilterException>
    {
        if fc >= fs/2.0 {
            return Err( FilterException::CutoffFreqTooHigh );
        }
        if fc < 0.0 || fs < 0.0 {
            return Err( FilterException::NegativeFreq );
        }
        if degree < 2 {
            return Err( FilterException::InvalidDegree );
        }

        let mut filter: Filter = Filter{
            cutoff_freq: fc,
            center_freq: -1.0,
            bandwidth : -1.0,
            sample_freq: fs,

            a: vec![0.0; degree+1],
            b: vec![0.0; degree+1],
            degree: degree,
            filter_type: FilterTypes::ButterworthHighpass,

            x: vec![0.0; degree+1],
            y: vec![0.0; degree+1],

            z_poles: vec![Complex::ZERO; degree],
            zeros: vec![Complex::ZERO; degree]
        };


        // Frequency prewarping
        #[allow(nonstandard_style)]
        let Fc: f64 = fs / PI * f64::tan( PI * fc / fs );
        let wc: f64 = 2.0 * PI * Fc;

        // Calculate the poles in the s plane and convert them to the z plane
        for k in 0..degree as usize {
            let theta: f64 =
                (PI + 2.0*PI*(k as f64)) /
                (2.0 * (degree as f64)) +
                PI/2.0;

            let s_pole: Complex<f64> = wc * (theta * Complex::I).exp();

            // The minus in front prepares the pole for the polynomial
            // expansion in which a part of the polynomial is like (z - pole)
            filter.z_poles[k] =
                -(1.0 + s_pole/(2.0*fs)) /
                (1.0 - s_pole/(2.0*fs));
        }

        // Calculate the unnormalized numerator coefficients (b coefficients)
        // similar to the Pascal's triangle
        for i in 0..degree as usize {
            filter.zeros[i] = -Complex::ONE;
        }

        // Calculate the numerator coefficients (a coefficients)
        let b_coeffs_complex = expand_polynomial( &filter.zeros, degree );
        let a_coeffs_complex = expand_polynomial( &filter.z_poles, degree );

        let a_coeffs = complex_to_real( &a_coeffs_complex );
        let mut b_coeffs = complex_to_real( &b_coeffs_complex );

        let mut a_sum: f64 = 0.0;
        let mut b_sum: f64 = 0.0;

        // Determine the gain normalization factor
        for i in 0..=degree as usize {
            a_sum += a_coeffs[i].abs();
            b_sum += b_coeffs[i].abs();
        }

        let gain_normalization: f64 = a_sum / b_sum;

        // Normalize the numerator (b) coefficients and turn around their order
        // to map e.g. z^0 to z^-2 and z^1 to z^-1
        for i in 0..=degree as usize {
            b_coeffs[i] *= gain_normalization;

            filter.a[degree - i] = a_coeffs[i];
            filter.b[degree - i] = b_coeffs[i];
        }

        return Ok( filter );
    } /* butterworth_highpass() */


    /*
    Create a Butterworth band pass filter

    Args:
    - fc       : Center frequency in Hz
    - bw       : Band width in Hz
    - fs       : Sampling frequency in Hz
    - degree   : Degree of the Butterworth filter

    Returns:
    - Result<Filter, FilterException>
        -> On Success: Ok(Filter)
        -> On Failure:
            - Err( FilterException::CutoffFreqTooHigh )
            (The center frequency must be smaller than fs/2 and the band
                may also not stretch to frequencies lower than 0 Hz or higher
                than fs/2) -> Sampling theorem
            - Err( FilterException::NegativeFreq )
                (If fc or fs are negative - must be positive)
            - Err( FilterException::InvalidDegree )
                (The degree must be at least 2)
    */
    pub fn butterworth_bandpass( fc: f64, bw: f64, fs: f64, degree: usize )
        -> Result<Filter, FilterException>
    {
        if fc < 0.0 || fs < 0.0 || bw < 0.0 {
            return Err( FilterException::NegativeFreq );
        }
        if degree < 2 {
            return Err( FilterException::InvalidDegree );
        }
        if fc-bw < 0.0 || fc+bw >= fs/2.0 {
            return Err( FilterException::CutoffFreqTooHigh );
        }


        let mut filter: Filter = Filter{
            cutoff_freq: -1.0,
            center_freq: fc,
            bandwidth  : bw,
            sample_freq: fs,

            a: vec![0.0; 2*degree+1],
            b: vec![0.0; 2*degree+1],
            degree: 2*degree,
            filter_type: FilterTypes::ButterworthBandpass,

            x: vec![0.0; 2*degree+1],
            y: vec![0.0; 2*degree+1],

            z_poles: vec![Complex::ZERO; 2*degree],
            zeros: vec![Complex::ZERO; 2*degree]
        };

        // Frequency prewarping
        let f1: f64 = fc - bw / 2.0;
        let f2: f64 = fc + bw / 2.0;
        #[allow(nonstandard_style)]
        let F1: f64 = fs / PI * f64::tan( (PI*f1) / fs );
        #[allow(nonstandard_style)]
        let F2: f64 = fs / PI * f64::tan( (PI*f2) / fs );
        #[allow(nonstandard_style)]
        let BW: f64 = F2 - F1;
        #[allow(nonstandard_style)]
        let F0: f64 = f64::sqrt( F1 * F2 );
        let wc: f64 = 2.0 * PI * F0;

        // Calculate the poles in the s plane and convert them to the z plane
        let mut s_poles = vec![Complex::ZERO; 2*degree];
        for k in 0..degree as usize {
            let theta: f64 =
                (PI + 2.0*PI*(k as f64)) /
                (2.0 * (degree as f64)) +
                PI/2.0;

            let s_pole: Complex<f64> = (theta * Complex::I).exp();

            s_poles[2*k] =
                BW / (2.0*F0) * s_pole -
                Complex::<f64>::I * Complex::sqrt( 1.0 -
                (BW/(2.0*F0) * s_pole).powf(2.0) );
            s_poles[2*k+1] =
                BW / (2.0*F0) * s_pole +
                Complex::<f64>::I * Complex::sqrt( 1.0 -
                (BW/(2.0*F0) * s_pole).powf(2.0) );

            s_poles[2*k]   *= wc;
            s_poles[2*k+1] *= wc;

            // The minus in front prepares the pole for the polynomial
            // expansion in which a part of the polynomial is like (z - pole)
            filter.z_poles[2*k] =
                -( 1.0 + s_poles[2*k]/(2.0*fs) ) /
                 ( 1.0 - s_poles[2*k]/(2.0*fs) );
            filter.z_poles[2*k+1] =
                -( 1.0 + s_poles[2*k+1]/(2.0*fs) ) /
                 ( 1.0 - s_poles[2*k+1]/(2.0*fs) );
        }

        for i in 0..degree as usize {
            filter.zeros[i] = Complex::ONE;
            filter.zeros[degree+i] = -Complex::ONE;
        }

        // Calculate the numerator coefficients (a coefficients)
        let b_coeffs_complex = expand_polynomial( &filter.zeros, 2*degree );
        let a_coeffs_complex = expand_polynomial( &filter.z_poles, 2*degree );


        let a_coeffs = complex_to_real( &a_coeffs_complex );
        let mut b_coeffs = complex_to_real( &b_coeffs_complex );

        // Calculate the gain normalization factor K
        let w0: f64 = 2.0 * PI * ( fc / fs );

        let mut a_sum: Complex<f64> = Complex::ZERO;
        let mut b_sum: Complex<f64> = Complex::ZERO;

        for i in 0..=2*degree as usize {
            let zi = Complex::exp( -Complex::I * w0 * (i as f64) );

            a_sum += a_coeffs[i] * zi;
            b_sum += b_coeffs[i] * zi;
        }

        let gain_normalization: f64 = (a_sum / b_sum).norm();

        // Normalize the numerator (b) coefficients and turn around their order
        // to map e.g. z^0 to z^-2 and z^1 to z^-1
        for i in 0..2*degree+1 as usize {
            b_coeffs[i] *= gain_normalization;

            filter.a[2*degree - i] = a_coeffs[i];
            filter.b[2*degree - i] = b_coeffs[i];
        }

        return Ok( filter );
    } /* butterworth_bandpass() */



    /*
    Create a Butterworth band pass filter

    Args:
     - lower_freq : Lower frequency of the passband in Hz
     - upper_freq : Upper frequency of the passband in Hz
     - fs         : Sampling frequency in Hz
     - degree     : Degree of the Butterworth filter

    Returns:
    - Result<Filter, FilterException>
        -> On Success: Ok(Filter)
        -> On Failure:
            - Err( FilterException::CutoffFreqTooHigh )
                (The center frequency must be smaller than fs/2 and the band
                may also not stretch to frequencies lower than 0 Hz or higher
                than fs/2) -> Sampling theorem
            - Err( FilterException::InvalidFreq )
                (If upper_freq is less than lower_freq)
            - Err( FilterException::NegativeFreq )
                (If fc or fs are negative - must be positive)
            - Err( FilterException::InvalidDegree )
                (The degree must be at least 2)
    */
    pub fn butterworth_bandpass_from_to( lower_freq: f64, upper_freq: f64, fs: f64, degree: usize )
        -> Result<Filter, FilterException>
    {
        if lower_freq < 0.0 || upper_freq < 0.0 {
            return Err( FilterException::NegativeFreq );
        }
        if upper_freq <= lower_freq {
            return Err( FilterException::InvalidFreq );
        }

        let fc: f64 = (lower_freq + upper_freq) / 2.0;
        let bw: f64 = (upper_freq - lower_freq) / 2.0;

        return Self::butterworth_bandpass( fc, bw, fs, degree );
    } /* butterworth_bandpass_from_to() */


    /*
    Send samples through the IIR filter

    Args:
    - input    : Vec<f64> of input samples
    - output   : Vec<f64> to write the filtered samples into (must be of equal
                length as the input Vec)
    */
    pub fn run_filter( &mut self, input: &Vec<f64>, output: &mut Vec<f64> ) {
        for i in 0..input.len() as usize {
            for j in (1..=self.degree).rev() {
                self.x[j] = self.x[j-1];
                self.y[j] = self.y[j-1];
            }

            self.x[0] = input[i];
            self.y[0] = 0.0;

            for j in 0..self.degree as usize {
                self.y[0] += self.b[j] * self.x[j];
            }
            for j in 1..self.degree as usize {
                self.y[0] -= self.a[j] * self.y[j];
            }

            output[i] = self.y[0];
        }
    } /* run_filter() */


    /*
    Print a description of the generated filter with the filter type,
    its degree and its coefficients
    */
    pub fn print_filter( &self ) {
        println!( "-------------------------------------------" );

        match self.filter_type {
            FilterTypes::ButterworthLowpass => {
                print!( "BUTTERWORTH LOW PASS FILTER " );
            }

            FilterTypes::ButterworthHighpass => {
                print!( "BUTTERWORTH HIGH PASS FILTER " );
            }

            FilterTypes::ButterworthBandpass => {
                print!( "BUTTERWORTH BAND PASS FILTER " );
            }
        }

        println!( "(Degree={})", self.degree );

        match self.filter_type {
            FilterTypes::ButterworthLowpass |
            FilterTypes::ButterworthHighpass => {
                print!( "  Cutoff Frequency   : " );
                print_frequency( self.cutoff_freq, true );
                print!( "  Sampling Frequency : " );
                print_frequency( self.sample_freq, true );
                println!();
            }

            FilterTypes::ButterworthBandpass => {
                print!( "  Center Frequency   : " );
                print_frequency( self.center_freq, true );
                print!( "  Bandwidth          : " );
                print_frequency( self.bandwidth, true );
                print!( "  Sampling Frequency : " );
                print_frequency( self.sample_freq, true );
                println!();
            }
        }

        println!( "Poles (z plane)" );
        for i in 0..self.degree as usize {
            println!( "  {}", self.z_poles[i] );
        }

        println!( "\nZeros (z plane)" );
        for i in 0..self.degree as usize {
            println!( "  {}", self.zeros[i] );
        }

        println!( "\nCoefficients" );
        for i in 0..=self.degree as usize {
            println!(
                "  a[{:>2}]={}{:.5}    b[{:>2}]={}{:.5}",
                -(i as i32), if self.a[i] >= 0.0 { " " } else { "" }, self.a[i],
                -(i as i32), if self.b[i] >= 0.0 { " " } else { "" }, self.b[i]
            );
        }

        println!();
    } /* print_filter() */
}


/*--------------------------------------------------------------------*/


// UTILS

/*
Expand a polynomial and thereby calculate its coefficients

The function assumes a polynomial for 'poly' in the following form
    (z+n0)(z+n1)(z+n2)...
and transforms the polynomial into this form:
    a + bz + cz² + d³

Args:
 - poly     : The coefficients n0, n1, n2... of a polynomial of this form:
              (z+n0)(z+n1)(z+n2)... as a Vec of Complex<f64> values
 - degree   : Degree of the polynomial

Returns:
 - A Vec of Complex<f64> values with the coefficients a, b, c,... of the
   polynomial (Length is degree+1)
*/
fn expand_polynomial( poly: &Vec<Complex<f64>>, degree: usize )
    -> Vec<Complex<f64>>
{
    let mut exp_poly = vec![Complex::ZERO; degree+1];

    // The coefficients of the partially expanded polynomial
    // (left side of the multiplication)
    let mut left_poly = vec![Complex::ZERO; degree+1];

    // Next factor to multiply left_poly with
    // (right side of the multiplication)
    // The second entry is always 1 (corresponding to the coefficient of z)
    let mut right_poly = vec![Complex::ZERO; 2];

    left_poly[0]  = poly[0];
    left_poly[1]  = Complex::ONE;
    right_poly[1] = Complex::ONE;

    // Length of the partially expanded polynomial
    let mut left_len: i32 = 2;

    for i in 1..degree {
        // Reset the coefficients of the expanded polynomial to 0
        for j in 0..=degree {
            exp_poly[j] = Complex::ZERO;
        }

        // Get next polynomial coefficient from the right side
        right_poly[0] = poly[i];

        for j in 0..left_len as usize {
            for k in 0..2 as usize {
                exp_poly[j+k] += left_poly[j] * right_poly[k];
            }
        }

        // In every polynomial multiplication the degreee of the partially
        // expanded polynomial increases by 1
        left_len += 1;

        // The expanded polynomial becomes the new left partially expanded
        // polynomial for the next polynomial multiplication
        for j in 0..left_len as usize {
            left_poly[j] = exp_poly[j];
        }
    }

    return exp_poly;
} /* expand_polynomial() */


/*
Convert a Vec of complex numbers to real numbers
by extracting the real part

Args:
 - src  : Source Vec of Complex<f64> values

Returns:
 - Vec<f64> of the real parts of src
*/
fn complex_to_real( src: &Vec<Complex<f64>> ) -> Vec<f64> {
    let mut real = vec![0.0; src.len()];
    for i in 0..src.len() {
        real[i] = src[i].re;
    }
    return real;
} /* complex_to_real() */



/*
Print a frequency in Hz, kHz or MHz

Args:
 - freq     : Frequency in Hz
 - newline  : Print a new line character at the end
*/
fn print_frequency( freq: f64, newline: bool ) {
    let new_freq: f64 =
        if freq < 1000.0 {
            freq
        }
        else if freq >= 1000.0 && freq < 1000000.0 {
            freq / 1000.0
        }
        else if freq >= 1000000.0 && freq < 1000000000.0 {
            freq / 1000000.0
        }
        else {
            freq / 1000000000.0
        };

    if new_freq % 1.0 == 0.0 {
        if freq < 1000.0 {
            print!( "{:>3} Hz", freq as i64 );
        }
        else if freq >= 1000.0 && freq < 1000000.0 {
            print!( "{:>3} kHz", (freq/1000.0) as i64 );
        }
        else if freq >= 1000000.0 && freq < 1000000000.0 {
            print!( "{:>3} MHz", (freq/1000000.0)as i64 );
        }
        else {
            print!( "{:>3} GHz", (freq/1000000000.0)as i64 );
        }
    }
    else {
        if freq < 1000.0 {
            print!( "{:.3} Hz", freq );
        }
        else if freq >= 1000.0 && freq < 1000000.0 {
            print!( "{:.3} kHz", (freq/1000.0) );
        }
        else if freq >= 1000000.0 && freq < 1000000000.0 {
            print!( "{:.3} MHz", (freq/1000000.0) );
        }
        else {
            print!( "{:.3} GHz", (freq/1000000000.0) );
        }
    }

    if newline {
        println!();
    }
}
