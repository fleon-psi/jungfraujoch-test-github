// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "TCPImagePuller.h"
#include "../frame_serialize/CBORStream2Serializer.h"

#include <sys/socket.h>
#include <arpa/inet.h>
#include <netinet/tcp.h>
#include <unistd.h>
#include <cerrno>
#include <limits>
#include <netdb.h>

static std::pair<std::string, uint16_t> ParseTcpAddressPull(const std::string &addr) {
    const std::string prefix = "tcp://";
    if (addr.rfind(prefix, 0) != 0)
        throw JFJochException(JFJochExceptionCategory::InputParameterInvalid, "Invalid TCP address: " + addr);

    auto hp = addr.substr(prefix.size());
    auto p = hp.find_last_of(':');
    if (p == std::string::npos)
        throw JFJochException(JFJochExceptionCategory::InputParameterInvalid, "Invalid TCP address: " + addr);

    const auto host = hp.substr(0, p);
    const auto port_str = hp.substr(p + 1);

    int port_i = 0;
    try {
        size_t parsed = 0;
        port_i = std::stoi(port_str, &parsed);
        if (parsed != port_str.size())
            throw JFJochException(JFJochExceptionCategory::InputParameterInvalid,
                                  "Invalid TCP port in address: " + addr);
    } catch (...) {
        throw JFJochException(JFJochExceptionCategory::InputParameterInvalid, "Invalid TCP port in address: " + addr);
    }

    if (port_i < 1 || port_i > static_cast<int>(std::numeric_limits<uint16_t>::max()))
        throw JFJochException(JFJochExceptionCategory::InputParameterInvalid,
                              "TCP port out of range in address: " + addr);

    return {host, static_cast<uint16_t>(port_i)};
}

TCPImagePuller::TCPImagePuller(const std::string &tcp_addr,
                               std::optional<int32_t> rcv_buffer_size,
                               const std::string &repub_address,
                               const std::optional<int32_t> &repub_watermark,
                               const std::optional<size_t> &ring_size)
    : ImagePuller(DefaultQueueSize, ring_size.value_or(0)),
      addr(tcp_addr),
      receive_buffer_size(rcv_buffer_size) {
    auto parsed = ParseTcpAddressPull(tcp_addr);
    host = parsed.first;
    port = parsed.second;

    receiver_thread = std::thread(&TCPImagePuller::ReceiverThread, this);
    cbor_thread = std::thread(&TCPImagePuller::CBORThread, this);
    heartbeat_thread = std::thread(&TCPImagePuller::HeartbeatThread, this);

    if (!repub_address.empty()) {
        repub_socket = std::make_unique<ZMQSocket>(ZMQSocketType::Push);
        repub_socket->SendWaterMark(repub_watermark.value_or(default_repub_watermark));
        repub_socket->SendTimeout(RepubTimeout);
        repub_socket->Bind(repub_address);
        repub_thread = std::thread(&TCPImagePuller::RepubThread, this);
    }
}

bool TCPImagePuller::SendAll(const void *buf, size_t len) {
    const auto *p = static_cast<const uint8_t *>(buf);
    size_t sent = 0;
    while (sent < len) {
        if (disconnect)
            return false;

        int local_fd = -1;
        {
            std::unique_lock ul(fd_mutex);
            local_fd = fd;
        }
        if (local_fd < 0)
            return false;

        ssize_t rc = ::send(local_fd, p + sent, len - sent, MSG_NOSIGNAL);
        if (rc < 0) {
            if (errno == EINTR)
                continue;
            return false;
        }
        sent += static_cast<size_t>(rc);
    }
    return true;
}

bool TCPImagePuller::SendAck(const PullerAckMessage &ack) {
    std::lock_guard lg(send_mutex);

    TcpFrameHeader h{};
    h.type = static_cast<uint16_t>(TCPFrameType::ACK);
    h.run_number = ack.run_number;
    h.socket_number = ack.socket_number;
    h.image_number = ack.image_number;
    h.flags = 0;
    if (ack.ok)
        h.flags |= TCP_ACK_FLAG_OK;
    if (ack.fatal)
        h.flags |= TCP_ACK_FLAG_FATAL;
    if (!ack.error_text.empty())
        h.flags |= TCP_ACK_FLAG_HAS_ERROR_TEXT;

    h.ack_for = static_cast<uint16_t>(ack.ack_for);
    h.ack_processed_images = ack.processed_images;
    h.ack_code = static_cast<uint32_t>(ack.error_code);
    h.payload_size = ack.error_text.size();
    h.ack_fifo_occupancy = cbor_fifo.GetCurrentUtilization();
    h.ack_fifo_max_occupancy = cbor_fifo.Size();

    if (!SendAll(&h, sizeof(h)))
        return false;
    if (!ack.error_text.empty())
        return SendAll(ack.error_text.data(), ack.error_text.size());
    return true;
}

void TCPImagePuller::CBORThread() {
    auto ret = cbor_fifo.GetBlocking();
    while (ret.tcp_msg) {
        try {
            const auto type = static_cast<TCPFrameType>(ret.tcp_msg->header.type);
            if (type == TCPFrameType::CANCEL) {
                outside_fifo.PutBlocking(ret);
            } else {
                ret.cbor = CBORStream2Deserialize(ret.raw ? ret.raw->data : nullptr, ret.raw ? ret.raw->size : 0);
                outside_fifo.PutBlocking(ret);
                // A PREFLIGHT starts nothing, so it is not republished
                if (repub_socket && (type != TCPFrameType::PREFLIGHT)) {
                    if ((ret.cbor->msg_type == CBORImageType::START)
                        || (ret.cbor->msg_type == CBORImageType::END))
                        repub_fifo.PutBlocking(ret);
                    else if (RepubCanHold(ret.raw->size) && repub_fifo.Put(ret))
                        repub_bytes += ret.raw->size;
                }
            }
        } catch (const std::exception &e) {
            // std::exception: a bad_alloc in the deserialiser leaving this thread would end the process
            logger.ErrorException(e);
        }
        ret = cbor_fifo.GetBlocking();
    }
    if (repub_socket)
        repub_fifo.PutBlocking(ret);
    outside_fifo.PutBlocking(ret);
}

void TCPImagePuller::RepubThread() {
    auto ret = repub_fifo.GetBlocking();
    bool repub_active = false;

    while (ret.tcp_msg) {
        try {
            if (ret.cbor->msg_type == CBORImageType::START) {
                // Start message needs to be cleaned when running republish
                StartMessage msg = ret.cbor->start_message.value();
                msg.writer_notification_zmq_addr = "";
                std::vector<uint8_t> serialization_buffer(256 * 1024 * 1024);
                CBORStream2Serializer serializer(serialization_buffer.data(), serialization_buffer.size());
                serializer.SerializeSequenceStart(msg);
                repub_active = repub_socket->Send(serialization_buffer.data(), serializer.GetBufferSize(), true);
                if (repub_active)
                    logger.Info("Republish active");
            } else {
                if (repub_active)
                    repub_socket->Send(ret.raw->data, ret.raw->size, true);
            }
        } catch (const std::exception &e) {
            logger.ErrorException(e);
        }
        if (ret.cbor && (ret.cbor->msg_type != CBORImageType::START) && (ret.cbor->msg_type != CBORImageType::END))
            repub_bytes -= ret.raw->size;
        ret = repub_fifo.GetBlocking();
    }
    if (repub_active)
        logger.Info("Republish finished");
}

TCPImagePuller::~TCPImagePuller() {
    TCPImagePuller::Disconnect();
}

void TCPImagePuller::CloseSocket() {
    int old_fd = -1;
    {
        std::unique_lock ul(fd_mutex);
        if (fd >= 0) {
            old_fd = fd;
            fd = -1;
        }
    }

    if (old_fd >= 0) {
        shutdown(old_fd, SHUT_RDWR);
        close(old_fd);
    }
}

bool TCPImagePuller::EnsureConnected() {
    {
        std::unique_lock ul(fd_mutex);
        if (fd >= 0)
            return true;
    }

    addrinfo hints{};
    hints.ai_family = AF_UNSPEC; // Allow IPv4 or IPv6
    hints.ai_socktype = SOCK_STREAM;
    hints.ai_protocol = IPPROTO_TCP;

    addrinfo *res = nullptr;
    const std::string port_str = std::to_string(port);
    int gai_rc = getaddrinfo(host.c_str(), port_str.c_str(), &hints, &res);
    if (gai_rc != 0) {
        logger.Error(std::string("getaddrinfo failed for ") + host + ":" + port_str + " - " + gai_strerror(gai_rc));
        return false;
    }

    int new_fd = -1;
    for (addrinfo *ai = res; ai != nullptr; ai = ai->ai_next) {
        new_fd = socket(ai->ai_family, ai->ai_socktype, ai->ai_protocol);
        if (new_fd < 0)
            continue;

        if (receive_buffer_size)
            setsockopt(new_fd, SOL_SOCKET, SO_RCVBUF, &receive_buffer_size.value(), sizeof(int32_t));

        // Detects a silently dead pusher while recv() blocks; the pusher's settings, well clear of the 250 ms heartbeat
        int one = 1;
        setsockopt(new_fd, SOL_SOCKET, SO_KEEPALIVE, &one, sizeof(one));
        int idle = 30;
        int intvl = 10;
        int cnt = 3;
        setsockopt(new_fd, IPPROTO_TCP, TCP_KEEPIDLE, &idle, sizeof(idle));
        setsockopt(new_fd, IPPROTO_TCP, TCP_KEEPINTVL, &intvl, sizeof(intvl));
        setsockopt(new_fd, IPPROTO_TCP, TCP_KEEPCNT, &cnt, sizeof(cnt));

        if (connect(new_fd, ai->ai_addr, ai->ai_addrlen) == 0)
            break;

        close(new_fd);
        new_fd = -1;
    }

    freeaddrinfo(res);

    if (new_fd < 0)
        return false;

    {
        std::unique_lock ul(fd_mutex);
        if (fd >= 0) {
            close(new_fd);
            return true;
        }
        fd = new_fd;
    }

    logger.Info("TCP connected to " + addr);
    return true;
}

bool TCPImagePuller::ReadExact(void *buf, size_t size) {
    auto p = static_cast<uint8_t *>(buf);
    size_t got = 0;

    while (got < size) {
        if (disconnect)
            return false;

        int local_fd = -1;
        {
            std::unique_lock ul(fd_mutex);
            local_fd = fd;
        }
        if (local_fd < 0)
            return false;

        ssize_t rc = recv(local_fd, p + got, size - got, 0);
        if (rc == 0)
            return false;
        if (rc < 0) {
            if (errno == EINTR)
                continue;
            return false;
        }

        got += static_cast<size_t>(rc);
    }

    return true;
}

void TCPImagePuller::ReceiverThread() {
    try {
        while (!disconnect) {
            if (!EnsureConnected()) {
                std::this_thread::sleep_for(std::chrono::milliseconds(20));
                continue;
            }

            RawFrame frame{};
            if (!ReadExact(&frame.header, sizeof(frame.header))) {
                logger.Info("TCP receive failed, reconnecting to " + addr);
                CloseSocket();
                std::this_thread::sleep_for(std::chrono::milliseconds(20));
                continue;
            }

            if (frame.header.magic != JFJOCH_TCP_MAGIC || frame.header.version != JFJOCH_TCP_VERSION) {
                logger.Error("Invalid TCP frame header, reconnecting to " + addr);
                CloseSocket();
                std::this_thread::sleep_for(std::chrono::milliseconds(20));
                continue;
            }

            if (frame.header.payload_size > JFJOCH_TCP_MAX_PAYLOAD_SIZE) {
                logger.Error("Oversized TCP frame payload, reconnecting to " + addr);
                CloseSocket();
                std::this_thread::sleep_for(std::chrono::milliseconds(20));
                continue;
            }

            const auto frame_type = static_cast<TCPFrameType>(frame.header.type);

            // Respond to keepalive ping with a keepalive pong
            if (frame_type == TCPFrameType::KEEPALIVE) {
                if (frame.header.payload_size > 0) {
                    std::vector<uint8_t> discard(frame.header.payload_size);
                    if (!ReadExact(discard.data(), discard.size())) {
                        CloseSocket();
                        std::this_thread::sleep_for(std::chrono::milliseconds(20));
                        continue;
                    }
                }
                // Send keepalive pong back
                TcpFrameHeader pong{};
                pong.type = static_cast<uint16_t>(TCPFrameType::KEEPALIVE);
                pong.payload_size = 0;
                bool pong_ok;
                {
                    std::lock_guard lg(send_mutex);
                    pong_ok = SendAll(&pong, sizeof(pong));
                }
                if (!pong_ok) {
                    logger.Info("Keepalive pong send failed, reconnecting to " + addr);
                    CloseSocket();
                    std::this_thread::sleep_for(std::chrono::milliseconds(20));
                }
                continue;
            }

            // Ignore ACK on puller side
            if (frame_type == TCPFrameType::ACK) {
                if (frame.header.payload_size > 0) {
                    std::vector<uint8_t> discard(frame.header.payload_size);
                    if (!ReadExact(discard.data(), discard.size())) {
                        CloseSocket();
                    }
                }
                continue;
            }

            ImagePullerOutput out;
            out.tcp_msg = std::make_shared<RawFrame>();
            out.tcp_msg->header = frame.header;

            if (frame.header.payload_size > 0) {
                // A full ring holds the read here: the socket buffer fills and the pusher's send blocks
                out.raw = ring.Allocate(frame.header.payload_size);
                if (!out.raw)
                    break; // Stop() - the puller is being disconnected.
                if (!ReadExact(out.raw->data, out.raw->size)) {
                    logger.Info("TCP payload read failed, reconnecting to " + addr);
                    CloseSocket();
                    std::this_thread::sleep_for(std::chrono::milliseconds(20));
                    continue;
                }
            }
            out.received = std::chrono::steady_clock::now();

            cbor_fifo.PutBlocking(out);
        }
    } catch (const JFJochException &e) {
        logger.ErrorException(e);
    } catch (const std::exception &e) {
        logger.Error(std::string("Unhandled exception in ReceiverThread: ") + e.what());
    } catch (...) {
        logger.Error("Unhandled unknown exception in ReceiverThread");
    }

    CloseSocket();
    cbor_fifo.PutBlocking(ImagePullerOutput{});
}

void TCPImagePuller::HeartbeatThread() {
    // Tells the pusher we are alive even if the consuming pipeline is stalled
    while (!disconnect) {
        // Sleep in small slices so shutdown stays prompt.
        for (int i = 0; i < 5 && !disconnect; i++)
            std::this_thread::sleep_for(HeartbeatInterval / 5);
        if (disconnect)
            break;

        {
            std::unique_lock ul(fd_mutex);
            if (fd < 0)
                continue; // Not connected; ReceiverThread is (re)establishing the link.
        }

        TcpFrameHeader h{};
        h.type = static_cast<uint16_t>(TCPFrameType::BUSY);
        h.payload_size = 0;
        h.ack_fifo_occupancy = cbor_fifo.GetCurrentUtilization();
        h.ack_fifo_max_occupancy = cbor_fifo.Size();

        // Best effort: ReceiverThread notices a socket that is gone
        std::lock_guard lg(send_mutex);
        SendAll(&h, sizeof(h));
    }
}

void TCPImagePuller::Disconnect() {
    if (disconnect.exchange(true))
        return;

    CloseSocket();

    // As in ZMQImagePuller: nobody drains outside_fifo any more, and the joins below would hang
    cbor_fifo.Stop();
    repub_fifo.Stop();
    outside_fifo.Stop();
    // And ReceiverThread may be waiting for ring space that the stopped consumers will never free.
    ring.Stop();

    if (receiver_thread.joinable())
        receiver_thread.join();
    if (cbor_thread.joinable())
        cbor_thread.join();
    if (repub_thread.joinable())
        repub_thread.join();
    if (heartbeat_thread.joinable())
        heartbeat_thread.join();
}
