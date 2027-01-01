"""SDK compatibility layer. Keep long synchronous operations off the MCP event loop."""

import inspect
import logging
from functools import wraps
from typing import Any, get_type_hints

import anyio

try:
    from mcp.server.mcpserver import MCPServer

    SDK_V2 = True
except ModuleNotFoundError as exc:
    if exc.name != "mcp.server.mcpserver":
        raise
    from mcp.server.fastmcp import FastMCP as MCPServer

    SDK_V2 = False

from .workflows import TOOLS


def _async_tool(fn):
    @wraps(fn)
    async def invoke(**kwargs) -> dict:
        return await anyio.to_thread.run_sync(lambda: fn(**kwargs))

    # Resolve type aliases in their defining module before either SDK generates a schema.
    hints = get_type_hints(inspect.unwrap(fn))
    signature = inspect.signature(fn)
    invoke.__signature__ = signature.replace(
        parameters=[p.replace(annotation=hints[p.name]) for p in signature.parameters.values()],
        return_annotation=dict[str, Any],
    )
    invoke.__annotations__ = {**hints, "return": dict[str, Any]}
    return invoke


def create_server(host: str = "127.0.0.1", port: int = 8000) -> MCPServer:
    # Early FastMCP constructors accept these through **settings.
    kwargs = {} if SDK_V2 else {"host": host, "port": port}
    app = MCPServer("easymsa", **kwargs)
    for fn in TOOLS:
        app.add_tool(_async_tool(fn))
    return app


mcp = create_server()
(
    configure_backend_preference,
    inspect_fasta,
    prepare_fasta,
    run_msa,
    get_msa_job,
    refine_alignment,
    summarize_alignment,
    extract_subalignment,
) = TOOLS


def serve(transport: str = "stdio", host: str = "127.0.0.1", port: int = 8000) -> None:
    # HTTPX otherwise logs query-string credentials in the server's default INFO configuration.
    logging.getLogger("httpx").setLevel(logging.WARNING)
    if transport == "stdio":
        mcp.run(transport="stdio")
    elif not SDK_V2:
        create_server(host, port).run(transport="streamable-http")
    else:
        mcp.run(transport="streamable-http", host=host, port=port)
