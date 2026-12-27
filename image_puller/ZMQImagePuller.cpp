// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "ZMQImagePuller.h"
#include "../frame_serialize/CBORStream2Serializer.h"

#include <cstring>

ZMQImagePuller::ZMQImagePuller(const std::string &in_addr,
                               const std::string &repub_address,
    const std::optional<int32_t> &rcv_watermark,
    const std::optional<int32_t> &repub_watermark,
    const std::optional<size_t> &ring_size) :
        ImagePuller(DefaultQueueSize, ring_size.value_or(0)),
        socket (ZMQSocketType::Pull), addr(in_addr) {
    auto start_time = std::chrono::steady_clock::now();

    socket.ReceiveWaterMark(rcv_watermark.value_or(default_receive_watermark));
    socket.ReceiveTimeout(ReceiveTimeout);
    socket.Connect(addr);

    if (!repub_address.empty()) {
        repub_socket = std::make_unique<ZMQSocket>(ZMQSocketType::Push);
        repub_socket->SendWaterMark(repub_watermark.value_or(default_repub_watermark));
        repub_socket->SendTimeout(RepubTimeout);
        repub_socket->Bind(repub_address);
    }

    // Threads start only once the sockets are set up: a ZeroMQ socket must not be configured while another
    // thread receives on it, and a throw above must not leave running threads behind (std::terminate).
    puller_thread = std::thread(&ZMQImagePuller::PullerThread, this);
    cbor_thread = std::thread(&ZMQImagePuller::CBORThread, this);
    if (repub_socket)
        repub_thread = std::thread(&ZMQImagePuller::RepubThread, this);
    auto end_time = std::chrono::steady_clock::now();
    auto duration = std::chrono::duration<float>(end_time - start_time);
    logger.Info("ZMQImagePuller connected to {} in {:.3f} s", addr, duration.count());
}

ZMQImagePuller::~ZMQImagePuller() {
    ZMQImagePuller::Disconnect();
}

void ZMQImagePuller::Disconnect() {
    disconnect = 1;

    // Nothing drains outside_fifo any more: without Stop() a full queue would leave the joins below hanging
    cbor_fifo.Stop();
    repub_fifo.Stop();
    outside_fifo.Stop();
    // And PullerThread may be waiting for ring space that the stopped consumers will never free.
    ring.Stop();

    if (puller_thread.joinable())
        puller_thread.join();
    if (cbor_thread.joinable())
        cbor_thread.join();
    if (repub_thread.joinable())
        repub_thread.join();

    if (!addr.empty())
        socket.Disconnect(addr);

    addr = "";
}

void ZMQImagePuller::PullerThread() {
    while (true) {
        auto msg = std::make_shared<ZMQMessage>();
        bool received = false;
        while (!received) {
            if (disconnect) {
                cbor_fifo.PutBlocking(ImagePullerOutput{});
                return;
            }
            try {
                received = socket.Receive(*msg, false);
                if (!received)
                    std::this_thread::sleep_for(std::chrono::milliseconds(1));
            } catch (const JFJochException &e) {
                logger.ErrorException(e);
            }
        }
        ImagePullerOutput ret;
        ret.received = std::chrono::steady_clock::now();
        if (ring.GetCapacity() == 0) {
            // No ring: the ZeroMQ message itself is the buffer, kept alive by the region. No copy.
            ret.raw = std::shared_ptr<ReceiveBufferRegion>(new ReceiveBufferRegion{const_cast<uint8_t *>(msg->data()), msg->size()},
                                                           [msg](ReceiveBufferRegion *r) { delete r; });
        } else {
            // When the ring is full this waits and the socket is not read, so the sender's send blocks.
            // The broker's ZeroMQ pusher waits one second, then drops the image, so a ring too small for the writer's stalls costs images.
            ret.raw = ring.Allocate(msg->size());
            if (!ret.raw) {
                // Stop() - the puller is being disconnected.
                cbor_fifo.PutBlocking(ImagePullerOutput{});
                return;
            }
            if (msg->size() > 0)
                memcpy(ret.raw->data, msg->data(), msg->size());
        }
        cbor_fifo.PutBlocking(ret);
    }
}

void ZMQImagePuller::CBORThread() {
    auto ret = cbor_fifo.GetBlocking();

    while (ret.raw) {
        try {
            ret.cbor = CBORStream2Deserialize(ret.raw->data, ret.raw->size);
            // Suspend() of the receiver does not affect republish
            if (!suspend)
                outside_fifo.PutBlocking(ret);
            if (repub_socket) {
                if ((ret.cbor->msg_type == CBORImageType::START)
                    || (ret.cbor->msg_type == CBORImageType::END))
                    repub_fifo.PutBlocking(ret);
                else if (RepubCanHold(ret.raw->size) && repub_fifo.Put(ret))
                    repub_bytes += ret.raw->size;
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

void ZMQImagePuller::RepubThread() {
    auto ret = repub_fifo.GetBlocking();
    bool repub_active = false;

    while (ret.raw) {
        try {
            if (ret.cbor->msg_type == CBORImageType::START) {
                // Start message needs to be cleaned when running republish
                StartMessage msg = ret.cbor->start_message.value();
                msg.writer_notification_zmq_addr = "";
                std::vector<uint8_t> serialization_buffer(256*1024*1024);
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

void ZMQImagePuller::Suspend() {
    suspend = true;
    // What the last run left in the queue goes now, not at the next run, and so does a CBOR thread waiting on the full
    // queue - otherwise everything behind it, the start message of a series no receiver takes included, would wait out
    // the suspension and reach the next run.
    outside_fifo.Clear();
}

void ZMQImagePuller::ResumeAndClear() {
    outside_fifo.Clear();
    outside_fifo.ClearMaxUtilization();
    suspend = false;
}