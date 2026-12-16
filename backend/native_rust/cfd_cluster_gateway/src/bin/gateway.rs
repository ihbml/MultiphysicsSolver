//! cfd-gateway binary: Rust tokio/axum/mTLS IPC & Cluster Gateway CLI.

use cfd_cluster_gateway::gateway_core::{run_gateway, GatewayConfig};
use cfd_cluster_gateway::tls::{build_server_tls_config, install_crypto_provider, write_mtls_bundle};
use clap::Parser;
use std::net::SocketAddr;
use std::path::PathBuf;
use tokio_rustls::TlsAcceptor;

#[derive(Parser, Debug)]
#[command(name = "cfd-gateway", about = "CFDSolver Rust tokio/axum/mTLS IPC & Cluster Gateway")]
struct Args {
    #[arg(long, default_value = "127.0.0.1:8765")]
    bind: SocketAddr,

    #[arg(long)]
    auth_token: Option<String>,

    #[arg(long)]
    tls_cert: Option<PathBuf>,

    #[arg(long)]
    tls_key: Option<PathBuf>,

    #[arg(long)]
    tls_client_ca: Option<PathBuf>,

    /// Utility mode: generate ephemeral CA + server + client PEMs into <DIR> and exit.
    #[arg(long)]
    generate_mtls_dir: Option<PathBuf>,

    /// Optional extra SAN hostnames/IPs when using --generate-mtls-dir.
    #[arg(long)]
    extra_san: Vec<String>,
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

    if let Some(dir) = args.generate_mtls_dir {
        write_mtls_bundle(&dir, &args.extra_san)?;
        println!("GENERATED_MTLS_DIR {}", dir.display());
        return Ok(());
    }

    let (tls_acceptor, tls_mode) = match (&args.tls_cert, &args.tls_key) {
        (Some(cert_p), Some(key_p)) => {
            let cert_pem = std::fs::read(cert_p)?;
            let key_pem = std::fs::read(key_p)?;
            let ca_pem = match &args.tls_client_ca {
                Some(ca_p) => Some(std::fs::read(ca_p)?),
                None => None,
            };
            let mode = if ca_pem.is_some() { "mtls" } else { "tls" }.to_string();
            let srv_cfg = build_server_tls_config(&cert_pem, &key_pem, ca_pem.as_deref())?;
            (Some(TlsAcceptor::from(srv_cfg)), mode)
        }
        (None, None) => (None, "none".to_string()),
        _ => {
            return Err("Both --tls-cert and --tls-key must be provided together".into());
        }
    };

    run_gateway(GatewayConfig {
        bind_addr: args.bind,
        auth_token: args.auth_token,
        tls_mode,
        tls_acceptor,
    })
    .await?;
    Ok(())
}
