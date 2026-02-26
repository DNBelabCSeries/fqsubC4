use mimalloc::MiMalloc;

#[global_allocator]
static GLOBAL: MiMalloc = MiMalloc;

fn main() {
    if let Err(e) = fqsub_c4::extractor::run() {
        eprintln!("Error: {:?}", e);
        std::process::exit(1);
    }
}
