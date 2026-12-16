//! cfd_cluster_gateway - Rust tokio/axum/mTLS IPC & Cluster Gateway + Remote Worker Daemon.

pub mod chunk_codec;
pub mod gateway_core;
pub mod gateway_stream;
pub mod protocol;
pub mod solver_ffi;
pub mod tls;
pub mod worker_core;

pub const BACKEND_VERSION: &str = "0.5.6-rust-gateway";
pub const PROTOCOL_VERSION: &str = "2.0";
