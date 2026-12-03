"""Expose only the fixed portal upstream to the laboratory subnet (Python 3.6)."""
import asyncio
import ipaddress
import os
import sys

LISTEN, PORT, NETWORK, TUNNEL_PORT = sys.argv[1:]
SUBNET = ipaddress.ip_network(NETWORK)


async def pump(reader, writer):
    while True:
        chunk = await reader.read(65536)
        if not chunk:
            if writer.can_write_eof():
                writer.write_eof()
            return
        writer.write(chunk)
        await writer.drain()


async def serve(client, downstream):
    upstream = None
    try:
        addr = downstream.get_extra_info('peername')[0]
        if ipaddress.ip_address(addr) not in SUBNET:
            return
        remote, upstream = await asyncio.wait_for(asyncio.open_connection('127.0.0.1',int(TUNNEL_PORT)),5)
        await asyncio.gather(pump(client,upstream),pump(remote,downstream))
    except (OSError,asyncio.TimeoutError):
        pass
    finally:
        downstream.close()
        if upstream is not None:upstream.close()


def alive(loop):
    # The SSH client owns this listener. Exit if its stdout channel is gone.
    try:os.write(sys.stdout.fileno(),b'.\n')
    except OSError:loop.stop();return
    loop.call_later(5,alive,loop)


loop=asyncio.get_event_loop()
server=loop.run_until_complete(asyncio.start_server(serve,LISTEN,int(PORT)))
alive(loop)
try:loop.run_forever()
finally:
    server.close()
    loop.run_until_complete(server.wait_closed())
    loop.close()
