//! gateway_stream.rs - Single-port HTTP/WS vs raw TCP NDJSON stream multiplexer.

use crate::gateway_core::GatewayState;
use crate::protocol::{parse_jsonrpc_line, JsonRpcResponse, ERR_UNAUTHORIZED};
use axum::Router;
use hyper_util::rt::{TokioExecutor, TokioIo};
use hyper_util::server::conn::auto::Builder as AutoBuilder;
use serde_json::{json, Value};
use std::io;
use std::pin::Pin;
use std::sync::atomic::Ordering;
use std::sync::Arc;
use std::task::{Context, Poll};
use tokio::io::{AsyncBufReadExt, AsyncRead, AsyncReadExt, AsyncWrite, AsyncWriteExt, BufReader, ReadBuf};
use tower::Service;

const HTTP_PREFIXES: &[&[u8]] = &[
    b"GET ", b"POST ", b"HEAD ", b"PUT ", b"DELETE ", b"OPTIONS ",
];

struct PrefixedStream<S> {
    prefix: Vec<u8>,
    pos: usize,
    inner: S,
}

impl<S: AsyncRead + Unpin> AsyncRead for PrefixedStream<S> {
    fn poll_read(
        mut self: Pin<&mut Self>,
        cx: &mut Context<'_>,
        buf: &mut ReadBuf<'_>,
    ) -> Poll<io::Result<()>> {
        if self.pos < self.prefix.len() {
            let rem = &self.prefix[self.pos..];
            let n = rem.len().min(buf.remaining());
            buf.put_slice(&rem[..n]);
            self.pos += n;
            return Poll::Ready(Ok(()));
        }
        Pin::new(&mut self.inner).poll_read(cx, buf)
    }
}

impl<S: AsyncWrite + Unpin> AsyncWrite for PrefixedStream<S> {
    fn poll_write(mut self: Pin<&mut Self>, cx: &mut Context<'_>, buf: &[u8]) -> Poll<io::Result<usize>> {
        Pin::new(&mut self.inner).poll_write(cx, buf)
    }
    fn poll_flush(mut self: Pin<&mut Self>, cx: &mut Context<'_>) -> Poll<io::Result<()>> {
        Pin::new(&mut self.inner).poll_flush(cx)
    }
    fn poll_shutdown(mut self: Pin<&mut Self>, cx: &mut Context<'_>) -> Poll<io::Result<()>> {
        Pin::new(&mut self.inner).poll_shutdown(cx)
    }
}

fn looks_like_http(buf: &[u8]) -> bool {
    HTTP_PREFIXES.iter().any(|p| buf.starts_with(p))
}

async fn handle_ndjson_stream<S>(stream: S, state: Arc<GatewayState>)
where
    S: AsyncRead + AsyncWrite + Unpin + Send + 'static,
{
    state.client_count.fetch_add(1, Ordering::Relaxed);
    let (reader, mut writer) = tokio::io::split(stream);
    let mut lines = BufReader::new(reader).lines();
    let mut authenticated = state.auth_token.is_none();

    while let Ok(Some(line)) = lines.next_line().await {
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        let resp = match parse_jsonrpc_line(trimmed) {
            Err(e) => Some(e),
            Ok(mut req) => {
                let req_id = req.id.clone().unwrap_or(Value::Null);
                if req.method == "auth.login" {
                    let tok = req.params.get("token").and_then(|v| v.as_str());
                    if state.token_valid(tok) {
                        authenticated = true;
                        req.id.map(|id| JsonRpcResponse::success(json!({ "authenticated": true }), id))
                    } else {
                        Some(JsonRpcResponse::error(
                            ERR_UNAUTHORIZED,
                            "Unauthorized: invalid bearer token",
                            None,
                            req_id,
                        ))
                    }
                } else {
                    if !authenticated {
                        let inline = req.params.get("_auth_token").and_then(|v| v.as_str());
                        if state.token_valid(inline) {
                            authenticated = true;
                        } else {
                            let err = JsonRpcResponse::error(
                                ERR_UNAUTHORIZED,
                                "Unauthorized: valid bearer token required",
                                None,
                                req_id,
                            );
                            if writer.write_all(err.to_ndjson().as_bytes()).await.is_err() {
                                break;
                            }
                            let _ = writer.flush().await;
                            continue;
                        }
                    }
                    if let Some(obj) = req.params.as_object_mut() {
                        obj.remove("_auth_token");
                    }
                    state.dispatch_rpc(req).await
                }
            }
        };
        if let Some(r) = resp {
            if writer.write_all(r.to_ndjson().as_bytes()).await.is_err() {
                break;
            }
            let _ = writer.flush().await;
        }
    }
    state.client_count.fetch_sub(1, Ordering::Relaxed);
}

pub async fn handle_multiplexed_stream<S>(mut stream: S, router: Router, state: Arc<GatewayState>)
where
    S: AsyncRead + AsyncWrite + Unpin + Send + 'static,
{
    let mut peek = [0u8; 8];
    let n = match stream.read(&mut peek).await {
        Ok(0) | Err(_) => return,
        Ok(n) => n,
    };
    let prefixed = PrefixedStream {
        prefix: peek[..n].to_vec(),
        pos: 0,
        inner: stream,
    };

    if looks_like_http(&peek[..n]) {
        let io = TokioIo::new(prefixed);
        let service = hyper::service::service_fn(move |req: hyper::Request<hyper::body::Incoming>| {
            let mut app = router.clone();
            async move { app.call(req).await }
        });
        let _ = AutoBuilder::new(TokioExecutor::new())
            .serve_connection_with_upgrades(io, service)
            .await;
    } else {
        handle_ndjson_stream(prefixed, state).await;
    }
}
