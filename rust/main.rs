mod iir_filters;
use crate::iir_filters::Filter;

fn main() {
    let filter: Filter =
        match Filter::butterworth_bandpass( 38.0, 17.0, 240.0, 2 ) {
            Ok(value) => value,
            Err(e) => panic!("ERROR")
        };
    filter.print_filter();
}
