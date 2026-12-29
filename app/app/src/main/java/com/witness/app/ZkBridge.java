package com.witness.app;

import android.content.ClipData;
import android.content.ClipboardManager;
import android.content.Context;
import android.content.SharedPreferences;
import android.os.Handler;
import android.os.Looper;
import android.webkit.JavascriptInterface;

import java.util.concurrent.CountDownLatch;
import java.util.concurrent.TimeUnit;
import java.util.concurrent.atomic.AtomicBoolean;

import com.chaquo.python.PyObject;
import com.chaquo.python.Python;

/**
 * JS <-> Python 桥：prove / verify / solve 走 Python；
 * copyToClipboard / getLang / setLang 是原生小功能（剪贴板、语言偏好）。
 * precision: 精确度分母 k（最终精度 1/k）；精确方程可传空串。
 * 返回值一律是 JSON 字符串：{"ok":true,...} 或 {"ok":false,"error":"..."}。
 */
public class ZkBridge {

    private final PyObject api;
    private final Context context;

    public ZkBridge(Context context) {
        this.context = context.getApplicationContext();
        this.api = Python.getInstance().getModule("zk_api");
    }

    /** WebView 里 navigator.clipboard 不可用，改走原生 ClipboardManager。
     *  成功返回 "ok"，失败返回 "error"，JS 据此显示，禁止假成功。 */
    @JavascriptInterface
    public String copyToClipboard(final String text) {
        final AtomicBoolean done = new AtomicBoolean(false);
        final CountDownLatch latch = new CountDownLatch(1);
        new Handler(Looper.getMainLooper()).post(() -> {
            try {
                ClipboardManager cm = (ClipboardManager)
                        context.getSystemService(Context.CLIPBOARD_SERVICE);
                if (cm != null) {
                    cm.setPrimaryClip(ClipData.newPlainText("Witness proof", text));
                    done.set(true);
                }
            } catch (Exception ignored) {
            } finally {
                latch.countDown();
            }
        });
        try {
            latch.await(2, TimeUnit.SECONDS);
        } catch (InterruptedException e) {
            Thread.currentThread().interrupt();
        }
        return done.get() ? "ok" : "error";
    }

    @JavascriptInterface
    public String getLang() {
        SharedPreferences p = context.getSharedPreferences("witness", Context.MODE_PRIVATE);
        return p.getString("lang", "");
    }

    @JavascriptInterface
    public String setLang(String lang) {
        if ("zh".equals(lang) || "en".equals(lang)) {
            context.getSharedPreferences("witness", Context.MODE_PRIVATE)
                    .edit().putString("lang", lang).apply();
            return "ok";
        }
        return "error";
    }

    @JavascriptInterface
    public String prove(String equation, String witness, String precision) {
        try {
            PyObject r = api.callAttr("prove", equation, witness, precision);
            return r.toString();
        } catch (Exception e) {
            return "{\"ok\":false,\"error\":\"" + escape(String.valueOf(e)) + "\"}";
        }
    }

    @JavascriptInterface
    public String verify(String equation, String proofJson, String precision) {
        try {
            PyObject r = api.callAttr("verify", equation, proofJson, precision);
            return r.toString();
        } catch (Exception e) {
            return "{\"ok\":false,\"error\":\"" + escape(String.valueOf(e)) + "\"}";
        }
    }

    @JavascriptInterface
    public String solve(String equation, String decimals) {
        try {
            PyObject r = api.callAttr("solve", equation, decimals);
            return r.toString();
        } catch (Exception e) {
            return "{\"ok\":false,\"error\":\"" + escape(String.valueOf(e)) + "\"}";
        }
    }

    private static String escape(String s) {
        return s.replace("\\", "\\\\")
                .replace("\"", "\\\"")
                .replace("\n", " ")
                .replace("\r", " ");
    }
}
