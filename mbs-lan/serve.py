"""Serve the same application on the workstation loopback and laboratory LAN."""
from contextlib import ExitStack
import socket
import os
import threading
import time
from http.client import HTTPConnection, HTTPException

import uvicorn
from settings import CONFIG

WEB = CONFIG["web"]


def queue_watchdog(address, period):
    if address.startswith('@'):
        address = '\0' + address[1:]
    with socket.socket(socket.AF_UNIX,socket.SOCK_DGRAM) as notify:
        while True:
            client = HTTPConnection('127.0.0.1' if WEB['listen'][0]=='0.0.0.0' else WEB['listen'][0],WEB['port'],timeout=6)
            try:
                client.request('GET','/api/queue')
                response = client.getresponse()
                if response.status==200 and response.read().startswith(b'['):
                    notify.sendto(b'WATCHDOG=1',address)
            except (OSError,HTTPException):
                pass
            finally:
                client.close()
            time.sleep(period)


def main():
    config = uvicorn.Config('portal:app', access_log=False, proxy_headers=False, timeout_graceful_shutdown=5)
    with ExitStack() as handles:
        sockets = []
        for address in WEB['listen']:
            listener = handles.enter_context(socket.socket(socket.AF_INET, socket.SOCK_STREAM))
            listener.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
            listener.bind((address, WEB['port']))
            sockets.append(listener)
        if os.environ.get('NOTIFY_SOCKET') and os.environ.get('WATCHDOG_USEC'):
            period=int(os.environ['WATCHDOG_USEC'])/4_000_000
            threading.Thread(target=queue_watchdog,args=(os.environ['NOTIFY_SOCKET'],period),daemon=True).start()
        uvicorn.Server(config).run(sockets=sockets)


if __name__ == '__main__':
    main()
