//! Mutual TLS (mTLS) certificate generation and `rustls` 0.23 configuration.

use std::io::BufReader;
use std::path::Path;
use std::sync::Arc;

use rcgen::{
    BasicConstraints, CertificateParams, DnType, ExtendedKeyUsagePurpose, IsCa, KeyPair,
    KeyUsagePurpose,
};
use rustls::pki_types::{CertificateDer, PrivateKeyDer};
use rustls::server::WebPkiClientVerifier;
use rustls::{ClientConfig, RootCertStore, ServerConfig};

/// Installs the `ring` crypto provider as the process-wide `rustls` default (idempotent).
#[allow(deprecated)]
pub fn install_crypto_provider() {
    let _ = rustls::crypto::ring::default_provider().install_default();
}

#[derive(Debug, Clone)]
pub struct TlsBundle {
    pub ca_cert_pem: String,
    pub server_cert_pem: String,
    pub server_key_pem: String,
    pub client_cert_pem: String,
    pub client_key_pem: String,
}

/// Generates an ephemeral CA plus signed server and client certificates for mTLS.
pub fn generate_mtls_bundle(extra_sans: &[String]) -> Result<TlsBundle, String> {
    let ca_key = KeyPair::generate().map_err(|e| format!("CA keygen failed: {e}"))?;
    let mut ca_params = CertificateParams::default();
    ca_params.is_ca = IsCa::Ca(BasicConstraints::Unconstrained);
    ca_params.key_usages = vec![KeyUsagePurpose::KeyCertSign, KeyUsagePurpose::CrlSign];
    ca_params.use_authority_key_identifier_extension = true;
    ca_params.distinguished_name.push(DnType::CommonName, "CFDSolver Cluster Root CA");
    let ca_cert = ca_params.self_signed(&ca_key).map_err(|e| format!("CA self-sign failed: {e}"))?;

    let mut sans = vec!["localhost".to_string(), "127.0.0.1".to_string(), "::1".to_string()];
    for san in extra_sans {
        let s = san.trim();
        if !s.is_empty() && !sans.iter().any(|x| x == s) {
            sans.push(s.to_string());
        }
    }

    let server_key = KeyPair::generate().map_err(|e| format!("Server keygen failed: {e}"))?;
    let mut srv_params = CertificateParams::new(sans).map_err(|e| format!("Server SANs error: {e}"))?;
    srv_params.is_ca = IsCa::NoCa;
    srv_params.key_usages = vec![KeyUsagePurpose::DigitalSignature];
    srv_params.extended_key_usages = vec![ExtendedKeyUsagePurpose::ServerAuth];
    srv_params.use_authority_key_identifier_extension = true;
    srv_params.distinguished_name.push(DnType::CommonName, "CFDSolver Cluster Gateway");
    let server_cert = srv_params
        .signed_by(&server_key, &ca_cert, &ca_key)
        .map_err(|e| format!("Server cert sign failed: {e}"))?;

    let client_key = KeyPair::generate().map_err(|e| format!("Client keygen failed: {e}"))?;
    let mut cli_params =
        CertificateParams::new(vec!["cfd-worker".to_string()]).map_err(|e| format!("Client SANs error: {e}"))?;
    cli_params.is_ca = IsCa::NoCa;
    cli_params.key_usages = vec![KeyUsagePurpose::DigitalSignature];
    cli_params.extended_key_usages = vec![ExtendedKeyUsagePurpose::ClientAuth];
    cli_params.use_authority_key_identifier_extension = true;
    cli_params.distinguished_name.push(DnType::CommonName, "CFDSolver Cluster Client");
    let client_cert = cli_params
        .signed_by(&client_key, &ca_cert, &ca_key)
        .map_err(|e| format!("Client cert sign failed: {e}"))?;

    Ok(TlsBundle {
        ca_cert_pem: ca_cert.pem(),
        server_cert_pem: server_cert.pem(),
        server_key_pem: server_key.serialize_pem(),
        client_cert_pem: client_cert.pem(),
        client_key_pem: client_key.serialize_pem(),
    })
}

/// Generates an mTLS bundle and writes `ca.crt`, `server.crt`, `server.key`, `client.crt`, `client.key`.
pub fn write_mtls_bundle(dir: &Path, extra_sans: &[String]) -> Result<TlsBundle, String> {
    std::fs::create_dir_all(dir)
        .map_err(|e| format!("Failed to create TLS dir {}: {e}", dir.display()))?;
    let bundle = generate_mtls_bundle(extra_sans)?;
    for (name, content) in [
        ("ca.crt", &bundle.ca_cert_pem),
        ("server.crt", &bundle.server_cert_pem),
        ("server.key", &bundle.server_key_pem),
        ("client.crt", &bundle.client_cert_pem),
        ("client.key", &bundle.client_key_pem),
    ] {
        let p = dir.join(name);
        std::fs::write(&p, content).map_err(|e| format!("Failed to write {}: {e}", p.display()))?;
    }
    Ok(bundle)
}

fn parse_certs(pem: &[u8]) -> Result<Vec<CertificateDer<'static>>, String> {
    let certs: Vec<_> = rustls_pemfile::certs(&mut BufReader::new(pem))
        .collect::<Result<Vec<_>, _>>()
        .map_err(|e| format!("Failed to parse PEM certs: {e}"))?;
    if certs.is_empty() {
        return Err("No certificates found in PEM input".to_string());
    }
    Ok(certs)
}

fn parse_private_key(pem: &[u8]) -> Result<PrivateKeyDer<'static>, String> {
    rustls_pemfile::private_key(&mut BufReader::new(pem))
        .map_err(|e| format!("Failed to parse PEM private key: {e}"))?
        .ok_or_else(|| "No private key found in PEM input".to_string())
}

fn build_root_store(ca_pem: &[u8]) -> Result<RootCertStore, String> {
    let mut roots = RootCertStore::empty();
    for cert in parse_certs(ca_pem)? {
        roots.add(cert).map_err(|e| format!("Failed to add CA cert: {e}"))?;
    }
    Ok(roots)
}

/// Builds a `rustls::ServerConfig`, enforcing strict mTLS when `client_ca_pem` is `Some`.
#[allow(deprecated)]
pub fn build_server_tls_config(
    cert_pem: &[u8],
    key_pem: &[u8],
    client_ca_pem: Option<&[u8]>,
) -> Result<Arc<ServerConfig>, String> {
    install_crypto_provider();
    let certs = parse_certs(cert_pem)?;
    let key = parse_private_key(key_pem)?;
    let config = if let Some(ca_pem) = client_ca_pem {
        let roots = build_root_store(ca_pem)?;
        let verifier = WebPkiClientVerifier::builder(Arc::new(roots))
            .build()
            .map_err(|e| format!("WebPKI client verifier error: {e}"))?;
        ServerConfig::builder()
            .with_client_cert_verifier(verifier)
            .with_single_cert(certs, key)
            .map_err(|e| format!("mTLS ServerConfig error: {e}"))?
    } else {
        ServerConfig::builder()
            .with_no_client_auth()
            .with_single_cert(certs, key)
            .map_err(|e| format!("TLS ServerConfig error: {e}"))?
    };
    Ok(Arc::new(config))
}

/// Builds a `rustls::ClientConfig` trusting `ca_pem`, with optional client identity for mTLS.
#[allow(deprecated)]
pub fn build_client_tls_config(
    ca_pem: &[u8],
    client_cert_pem: Option<&[u8]>,
    client_key_pem: Option<&[u8]>,
) -> Result<Arc<ClientConfig>, String> {
    install_crypto_provider();
    let roots = build_root_store(ca_pem)?;
    let builder = ClientConfig::builder().with_root_certificates(roots);
    let config = match (client_cert_pem, client_key_pem) {
        (Some(c), Some(k)) => builder
            .with_client_auth_cert(parse_certs(c)?, parse_private_key(k)?)
            .map_err(|e| format!("mTLS ClientConfig error: {e}"))?,
        (None, None) => builder.with_no_client_auth(),
        _ => return Err("client_cert_pem and client_key_pem must both be provided or both omitted".to_string()),
    };
    Ok(Arc::new(config))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bundle_generation_and_tls_configs() {
        let b = generate_mtls_bundle(&["gateway.local".to_string(), "10.0.0.5".to_string()]).unwrap();
        assert!(b.ca_cert_pem.contains("BEGIN CERTIFICATE"));
        assert!(b.server_cert_pem.contains("BEGIN CERTIFICATE"));
        assert!(b.server_key_pem.contains("BEGIN PRIVATE KEY"));
        assert!(b.client_cert_pem.contains("BEGIN CERTIFICATE"));
        assert!(b.client_key_pem.contains("BEGIN PRIVATE KEY"));

        assert!(build_server_tls_config(
            b.server_cert_pem.as_bytes(),
            b.server_key_pem.as_bytes(),
            Some(b.ca_cert_pem.as_bytes()),
        ).is_ok());
        assert!(build_client_tls_config(
            b.ca_cert_pem.as_bytes(),
            Some(b.client_cert_pem.as_bytes()),
            Some(b.client_key_pem.as_bytes()),
        ).is_ok());
        assert!(build_client_tls_config(b.ca_cert_pem.as_bytes(), None, None).is_ok());
    }
}
