//! cfd-worker binary: Headless Rust Remote Worker Daemon with C++20 FFI + CFDFLD04 + CFDFLD03.

use cfd_cluster_gateway::tls::install_crypto_provider;
use cfd_cluster_gateway::worker_core::{run_worker, WorkerConfig};
use clap::Parser;
use std::path::PathBuf;
use uuid::Uuid;

#[derive(Parser, Debug)]
#[command(name = "cfd-worker", about = "CFDSolver Headless Rust Remote Worker Daemon")]
struct Args {
    #[arg(long, default_value = "ws://127.0.0.1:8765/ws/worker")]
    gateway_url: String,

    #[arg(long)]
    worker_id: Option<String>,

    #[arg(long)]
    auth_token: Option<String>,

    #[arg(long)]
    solver_lib: Option<PathBuf>,

    #[arg(long)]
    shm_slab: Option<String>,

    #[arg(long, default_value_t = 16)]
    shm_pool_mb: usize,

    #[arg(long)]
    tls_ca: Option<PathBuf>,

    #[arg(long)]
    tls_cert: Option<PathBuf>,

    #[arg(long)]
    tls_key: Option<PathBuf>,

    #[arg(long, default_value_t = 2)]
    heartbeat_secs: u64,
}

#[tokio::main]
async fn main() -> Result<(), Box<dyn std::error::Error>> {
    install_crypto_provider();
    tracing_subscriber::fmt()
        .with_env_filter(
            tracing_subscriber::EnvFilter::try_from_default_env()
                .unwrap_or_else(|_| tracing_subscriber::EnvFilter::new("info")),
        )
        .with_writer(std::io::stderr)
        .init();

    let args = Args::parse();
    let worker_id = args
        .worker_id
        .unwrap_or_else(|| format!("worker_{}", &Uuid::new_v4().simple().to_string()[..8]));

    run_worker(WorkerConfig {
        gateway_ws_url: args.gateway_url,
        worker_id,
        auth_token: args.auth_token,
        solver_lib_path: args.solver_lib,
        shm_slab_name: args.shm_slab,
        shm_pool_mb: args.shm_pool_mb,
        tls_ca: args.tls_ca,
        tls_cert: args.tls_cert,
        tls_key: args.tls_key,
        heartbeat_secs: args.heartbeat_secs,
    })
    .await?;
    Ok(())
}
