extends Node
class_name LiveClient

## Zero-dependency newline-delimited JSON TCP client for `rubble_bench_core --live`.
## Connects to 127.0.0.1:<port> using Godot's built-in StreamPeerTCP.

signal frame_received(frame: Dictionary)
signal status_changed(connected: bool, message: String)

var _peer: StreamPeerTCP = StreamPeerTCP.new()
var _connected: bool = false
var _connecting: bool = false
var _host: String = "127.0.0.1"
var _port: int = 9009
var _buffer: String = ""

func is_live_connected() -> bool:
	return _connected

func connect_to_server(host: String = "127.0.0.1", port: int = 9009) -> void:
	disconnect_from_server()
	_host = host
	_port = port
	_buffer = ""
	var err: int = _peer.connect_to_host(_host, _port)
	if err != OK:
		_connecting = false
		_connected = false
		status_changed.emit(false, "Connect failed (err %d)" % err)
		return
	_connecting = true
	status_changed.emit(false, "Connecting to %s:%d..." % [_host, _port])

func disconnect_from_server() -> void:
	if _connected or _connecting:
		_peer.disconnect_from_host()
	_connected = false
	_connecting = false
	_buffer = ""
	status_changed.emit(false, "DISCONNECTED")

func send_command(cmd: Dictionary) -> void:
	if not _connected:
		return
	var line: String = JSON.stringify(cmd) + "\n"
	var bytes: PackedByteArray = line.to_utf8_buffer()
	_peer.put_data(bytes)

func _process(_delta: float) -> void:
	if not _connected and not _connecting:
		return
	_peer.poll()
	var st: int = _peer.get_status()
	if st == StreamPeerTCP.STATUS_CONNECTING:
		return
	if st == StreamPeerTCP.STATUS_CONNECTED:
		if not _connected:
			_connected = true
			_connecting = false
			_peer.set_no_delay(true)
			status_changed.emit(true, "LIVE CONNECTED (%s:%d)" % [_host, _port])
		var avail: int = _peer.get_available_bytes()
		if avail > 0:
			var raw: Array = _peer.get_partial_data(avail)
			if raw.size() == 2 and int(raw[0]) == OK:
				var chunk_bytes: PackedByteArray = raw[1]
				_buffer += chunk_bytes.get_string_from_utf8()
				var latest_frame: Dictionary = {}
				while true:
					var nl: int = _buffer.find("\n")
					if nl == -1:
						break
					var line: String = _buffer.substr(0, nl).strip_edges()
					_buffer = _buffer.substr(nl + 1)
					if line.is_empty():
						continue
					var parsed: Variant = JSON.parse_string(line)
					if typeof(parsed) == TYPE_DICTIONARY:
						var d: Dictionary = parsed
						if str(d.get("type", "")) == "frame":
							latest_frame = d
				if not latest_frame.is_empty():
					frame_received.emit(latest_frame)
		return
	# STATUS_NONE or STATUS_ERROR
	_connected = false
	_connecting = false
	_buffer = ""
	status_changed.emit(false, "DISCONNECTED — start rust_core --live")
